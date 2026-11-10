#!/usr/bin/env python3
"""Download a frozen IMG Scaffold Cart selection, verify it, then remove it."""
import csv
import fcntl
import hashlib
import io
import json
import os
from contextlib import ExitStack
from pathlib import Path
from urllib.parse import urlencode,urljoin

from img_scaffold_web import ImgWeb,Page
from img_request_retry import configure
from img_scaffold_cart import table_records,fasta_batch
from img_gene_cart import remove_cart_selections
from nucleotide_common import now,write_json,fasta_records,validate_nucleotide
from script_config import ArgumentParser
from img_contig_cache import ContigCache


def export_existing(web,controls,entries):
    text,url=web.request('get',web.base_url+'?'+urlencode(controls['query']))
    forms=[(f,b) for f in Page(text).forms for b in f['buttons'] if b.get('name')==controls['export_button']]
    if len(forms)!=1:raise ValueError('Expected one existing full-scaffold export form')
    form,button=forms[0]
    if tuple(controls['full_scaffold_option']) not in form['fields']:raise ValueError('Full-scaffold nucleotide export is not selected')
    fields=[(n,v) for n,v in form['fields'] if n!=controls['selection_field']]
    fields.extend((controls['selection_field'],e['selection']) for e in entries)
    fields.append((button['name'],button['value']))
    body,_=web.request(form['method'],urljoin(url,form['action']),fields)
    wanted={(e['taxon'],e['scaffold']):e for e in entries}
    return fasta_batch(body,wanted)


def verify_saved(path,entries):
    wanted={e['taxon']+'|'+e['scaffold']:e for e in entries};seen={}
    with Path(path).open() as f:
        for header,seq in fasta_records(f):
            key=header.split()[0]
            if key not in wanted or key in seen:raise ValueError('Saved FASTA has unknown or duplicate scaffold')
            validate_nucleotide(seq)
            if len(seq)!=wanted[key]['length']:raise ValueError('Saved full-scaffold length mismatch')
            seen[key]=hashlib.sha256(seq.upper().encode()).hexdigest()
    if set(seen)!=set(wanted):raise ValueError('Saved FASTA is incomplete')
    return seen


def download(cfg):
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('a') as lock,ExitStack() as cleanup:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        snapshot=Path(cfg['snapshot']);entries=json.loads(snapshot.read_text());identity={'config':cfg,'snapshot_sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest()}
        if (out/'request.json').exists() and json.loads((out/'request.json').read_text())!=identity:raise ValueError('Existing job has a different snapshot/configuration')
        write_json(out/'request.json',identity)
        if len({(x['taxon'],x['scaffold']) for x in entries})!=len(entries):raise ValueError('Snapshot contains duplicate identities')
        settings=json.loads(Path(cfg['source_settings']).read_text());queries=settings['img_scaffold_retrieval.py']['queries'];ctl=queries['scaffold_cart']
        web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),cfg['max_hops'],queries,cfg['request_interval']),cfg)
        shared=ContigCache(cfg['scaffold_cache_database'],cfg['scaffold_cache_objects'],cfg['cache_timeout_seconds'])
        cleanup.callback(shared.close)
        state=dict(started=now(),requested_scaffolds=len(entries),expected_nucleotides=sum(e['length'] for e in entries),downloaded_scaffolds=0,removed_scaffolds=0,reused_shared_scaffolds=0,reused_transfer_scaffolds=0,newly_downloaded_scaffolds=0)
        def report(stage):
            state.update(stage=stage,updated=now());write_json(out/'status.json',state);print(json.dumps(state),flush=True)
        report('checking_cart')
        text,url=web.request('get',web.base_url+'?'+urlencode(ctl['query']));live=table_records(web,text,url)
        selections=set()
        for row in live:
            for form in Page('<form>'+row.get(ctl['selection_column'],'')+'</form>').forms:
                selections.update(c['value'] for c in form['choices'] if c['name']==ctl['selection_field'])
        expected={e['selection'] for e in entries}
        # If a previous run finished its removal, verify the durable output first.
        if not expected<=selections and not (out/'full_scaffolds.fna').exists():raise ValueError('Frozen scaffold selection is missing from the live cart')
        batches=out/'batches';batches.mkdir(exist_ok=True);limit=ctl['max_export_scaffolds'];report('downloading')
        for start in range(0,len(entries),limit):
            batch=entries[start:start+limit];path=batches/('%06d.fna'%start)
            if path.exists():
                verify_saved(path,batch);state['reused_transfer_scaffolds']+=len(batch)
            else:
                result={};missing=[]
                for e in batch:
                    seq=shared.get(e['taxon'],e['scaffold'],e['length'])
                    if seq is None:missing.append(e)
                    else:result[(e['taxon'],e['scaffold'])]=seq;state['reused_shared_scaffolds']+=1
                if missing:
                    result.update(export_existing(web,ctl,missing));state['newly_downloaded_scaffolds']+=len(missing)
                temporary=path.with_suffix('.partial')
                with temporary.open('w') as f:
                    for e in batch:
                        seq=result[(e['taxon'],e['scaffold'])];f.write('>'+e['taxon']+'|'+e['scaffold']+'\n')
                        for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')
                    f.flush();os.fsync(f.fileno())
                verify_saved(temporary,batch);temporary.replace(path)
            # The shared object/index is authoritative; transfer files are receipts.
            with path.open() as f:
                sequences={h.split()[0]:s for h,s in fasta_records(f)}
            for e in batch:
                shared.put(e['taxon'],e['scaffold'],e['length'],sequences[e['taxon']+'|'+e['scaffold']],cfg['base_url']+'?section=ScaffoldCart&page=index')
            state['downloaded_scaffolds']+=len(batch);report('downloading')
        final=out/'full_scaffolds.fna';tmp=out/'full_scaffolds.fna.partial'
        with tmp.open('wb') as f:
            for path in sorted(batches.glob('*.fna')):f.write(path.read_bytes())
            f.flush();os.fsync(f.fileno())
        hashes=verify_saved(tmp,entries);tmp.replace(final)
        with (out/'scaffolds.tsv').open('w') as f:
            cols=['taxon','scaffold','length','genome_name','fasta_record_id','sequence_sha256'];w=csv.DictWriter(f,fieldnames=cols,delimiter='\t');w.writeheader()
            for e in entries:
                key=e['taxon']+'|'+e['scaffold'];w.writerow({**{k:e[k] for k in cols[:4]},'fasta_record_id':key,'sequence_sha256':hashes[key]})
            f.flush();os.fsync(f.fileno())
        validation=dict(validated=now(),scaffolds=len(hashes),nucleotides=sum(e['length'] for e in entries),all_snapshot_ids_and_full_lengths_verified=True,fasta_sha256=hashlib.sha256(final.read_bytes()).hexdigest())
        write_json(out/'download_verified.json',validation);report('download_verified')
        if cfg['clear_downloaded_entries']:
            report('clearing_saved_entries')
            remove_cart_selections(web,ctl,expected)
            text,url=web.request('get',web.base_url+'?'+urlencode(ctl['query']));remaining=table_records(web,text,url);current=set()
            for row in remaining:
                for form in Page('<form>'+row.get(ctl['selection_column'],'')+'</form>').forms:
                    current.update(c['value'] for c in form['choices'] if c['name']==ctl['selection_field'])
            if expected&current:raise ValueError('Some saved entries remain in the cart')
            state.update(removed_scaffolds=len(expected),cart_remaining_entries=len(remaining));write_json(out/'cart_cleanup_verified.json',dict(verified=now(),removed_scaffolds=len(expected),remaining_entries=len(remaining),additional_entries_preserved=len(current-expected)))
        report('complete');return state


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.config.read_text())
    try:download(cfg)
    except BlockingIOError:raise SystemExit('Another download worker holds this job lock') from None
    except Exception as error:
        status=Path(cfg['output'])/'status.json'
        state=json.loads(status.read_text()) if status.exists() else {}
        state.update(stage='stopped_on_problem',updated=now(),failure=getattr(error,'reason',type(error).__name__))
        if hasattr(error,'detail'):state['failure_detail']=error.detail
        elif isinstance(error,ValueError):state['failure_detail']=str(error)
        write_json(status,state);print(json.dumps(state),flush=True);raise SystemExit(1) from None

if __name__=='__main__':main()
