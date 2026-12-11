#!/usr/bin/env python3
"""Resumable requested-protein IMG mapping, cache reuse, direct retrieval and report.

All runtime paths, release settings and concurrency are supplied in JSON.
No translation, sequence-based mapping or project-wide gene indexing.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import threading

AUTH_BLOCKED = threading.Event()

from scripts.deepclust.providers.img.img_batch_mapping import BatchMapper, discover_taxa
from scripts.deepclust.common.fasta_storage import open_source
from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.img_cached_sequences import cached_sequence
from scripts.deepclust.providers.img.download_img_scaffolds import fetch_isolated
from scripts.deepclust.common.nucleotide_common import fasta_records, jgi_native, jgi_project, now, write_json, Unresolved


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def import_exports(specs, wanted, mappings, sequences, report, progress_interval):
    """Only import official full records with matching saved sequence checksums."""
    for spec in specs:
        table, fasta=Path(spec['table']),Path(spec['fasta'])
        fingerprint=hashlib.sha256((sha(table)+sha(fasta)+hashlib.sha256('\n'.join(sorted(wanted)).encode()).hexdigest()).encode()).hexdigest()
        marker=Path(spec['receipt_directory'])/(fingerprint+'.json')
        if marker.exists():continue
        expected=defaultdict(list)
        with table.open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                protein=r.get('member_id') or r.get('protein') or r.get('sseqid')
                if protein not in wanted:continue
                if spec['provider']=='IMG':
                    if r.get('img_status')!='found':continue
                    taxon=r.get('img_project','').removeprefix('IMG_')
                    if not taxon.isdigit():continue
                    record=r['img_fasta_record_id'];scaffold=r['img_contig_id']
                    length=int(r['img_contig_length']);digest=r['img_contig_sha256']
                else:
                    if r.get('imgvr_exported')!='1' or r.get('imgvr_status')!='found_full_viral_contig':continue
                    if r.get('imgvr_taxon_ambiguous')=='1' or r.get('imgvr_contig_ambiguous')=='1':continue
                    if r.get('imgvr_original_coordinates')!='whole':continue
                    taxon=r['imgvr_taxon'];scaffold=r['imgvr_original_scaffold']
                    record=r['imgvr_record_id'];length=int(r['imgvr_length']);digest=r['imgvr_sequence_sha256']
                expected[record].append((protein,taxon,scaffold,length,digest))
        seen=set();count=0
        with fasta.open() as f:
            for header,seq in fasta_records(f):
                key=header.split()[0]
                if key not in expected:continue
                if key in seen:raise ValueError('Duplicate exported FASTA record')
                seen.add(key);seq=seq.upper();digest=hashlib.sha256(seq.encode()).hexdigest()
                for protein,taxon,scaffold,length,expected_sha in expected[key]:
                    if len(seq)!=length or digest!=expected_sha:raise ValueError('Exported DNA differs from mapping receipt')
                    sequences.put(taxon,scaffold,length,seq,str(fasta)+'#'+key,commit=False)
                    mappings._record('IMG',protein,jgi_native(protein),taxon,scaffold,length,'original_scaffold','','verified',dict(mapping_evidence='verified_prior_full_record',source_table=str(table),source_fasta=str(fasta),source_record=key,sequence_sha256=digest))
                    count+=1
                    if count%progress_interval==0:
                        sequences.db.commit();mappings.db.commit()
                        report('importing_prior_full_records',source=str(table),links=count)
        sequences.db.commit();mappings.db.commit()
        if set(expected)!=seen:raise ValueError('Mapping claims absent exported FASTA records')
        marker.parent.mkdir(parents=True,exist_ok=True)
        write_json(marker,dict(completed=now(),table=str(table),fasta=str(fasta),fingerprint=fingerprint,protein_links=count))
        report('imported_prior_full_records',source=str(table),links=count)


def resolve_taxa(proteins,mappings,project_cache,catalogue):
    result={};known=defaultdict(set)
    # Use the existing provider/protein index. A small batch must not repeatedly
    # scan every relationship accumulated by previous projects.
    for protein in proteins:
        # DISTINCT can make SQLite prefer the taxon-ordered native index and
        # scan all IMG rows per protein. The set below already deduplicates taxa.
        for (taxon,) in mappings.db.execute('select taxon from relationships '
                'where provider=? and protein=? and quality=?', ('IMG', protein, 'verified')):
            known[protein].add(taxon)
    aliases=dict(project_cache.db.execute('select alias,project_key from aliases'))
    gold=sqlite3.connect(Path(catalogue).resolve().as_uri()+'?mode=ro',uri=True)
    gold.row_factory=sqlite3.Row
    try:
        for protein in proteins:
            project=jgi_project(protein) or '';values=set(known[protein]) | mappings.taxa(protein,jgi_native(protein));key=aliases.get(project,'')
            if key.startswith('IMG_') and key[4:].isdigit():values.add(key[4:])
            composite=re.fullmatch(r'(Ga\d+)J\d+',project)
            row=gold.execute('select * from analysis_projects where gold_id=?',
                             (composite[1] if composite else project,)).fetchone() if project.startswith('Ga') else None
            if row and not composite:values.update(re.findall(r'\d+',row['img_taxon_ids'] or ''))
            item=dict(protein=protein,native=jgi_native(protein),taxon=next(iter(values)) if len(values)==1 else '',reason='taxon_ambiguous' if len(values)>1 else 'taxon_not_in_official_catalogues')
            # Composite historical IDs retain their complete native identifier.
            # GOLD supplies candidates only; the online discovery stage verifies
            # the exact gene and returned taxon before caching any relationship.
            if row:
                metadata=dict(gold_id=row['gold_id'],project_name=row['name'] if 'name' in row.keys() else '',
                              project_type=row['type'] if 'type' in row.keys() else '')
                catalogue_taxa=set(re.findall(r'\d+',row['img_taxon_ids'] or ''))
                if not composite or (item['taxon'] and item['taxon'] in catalogue_taxa):
                    item['project_metadata']=metadata
                if not values and composite:
                    item['catalogue_candidates']=[dict(metadata,taxon=t) for t in sorted(catalogue_taxa)]
            result[protein]=item
    finally:gold.close()
    return result


def map_batch(args):
    cfg,settings,rows=args
    if AUTH_BLOCKED.is_set():return [dict(row=r,status='unmapped',reason='browser_auth_required',links=[]) for r in rows]
    mapper=BatchMapper(cfg,settings)
    try:return mapper.map_rows(rows)
    except Exception as e:
        reason=e.reason if isinstance(e,Unresolved) else type(e).__name__
        if reason=='browser_auth_required':AUTH_BLOCKED.set()
        return [dict(row=r,status='unmapped',reason=reason,links=[]) for r in rows]
    finally:mapper.close()


def export_batch(args):
    cfg,entries=args
    if AUTH_BLOCKED.is_set():return entries,None,'browser_auth_required'
    try:return entries,fetch_isolated(cfg,entries),None
    except Exception as e:
        reason=e.reason if isinstance(e,Unresolved) else type(e).__name__
        if reason=='browser_auth_required':AUTH_BLOCKED.set()
        return entries,None,reason


def scan_cached_sources(entries, projects, sequences, metadata_directory, report):
    """Fallback scan of cached plain FASTAs; exact target IDs only, no global index."""
    aliases=dict(projects.db.execute('select alias,project_key from aliases'))
    groups=defaultdict(list)
    for e in entries:
        if sequences.get(e['taxon'],e['scaffold'],e['length']) is None:
            key=aliases.get(e['taxon'])
            if key:groups[key].append(e)
    for project,wanted in groups.items():
        targets=defaultdict(list)
        for e in wanted:
            targets[e['scaffold']].append(e)
            key=hashlib.sha256(json.dumps([e['taxon'],e['scaffold']],separators=(',',':')).encode()).hexdigest()
            path=Path(metadata_directory)/(key+'.json')
            if path.exists():
                m=json.loads(path.read_text())
                if (m['taxon'],m['scaffold'],m['length'])!=(e['taxon'],e['scaffold'],e['length']):raise ValueError('Conflicting cached original scaffold metadata')
                if m['original_id']!=e['scaffold']:targets[m['original_id']].append(e)
        for r in projects.db.execute("select distinct f.* from files f join project_files p using(version_key) where p.project_key=? and f.state='complete' and f.role in ('nucleotide','selected_nucleotide')",(project,)):
            path=Path(r['object_path'])
            if not path.is_file() or path.stat().st_size!=r['bytes']:continue
            with open_source(path) as f:
                if f.read(1)!=b'>':continue
            report('scanning_cached_source',project=project,source=str(path))
            seen=set()
            with open_source(path, 'rt') as f:
                for header,seq in fasta_records(f):
                    token=header.split()[0]
                    if token not in targets:continue
                    if token in seen:raise ValueError('Duplicate requested source FASTA ID')
                    seen.add(token)
                    for e in targets[token]:
                        if len(seq)!=e['length']:continue
                        sequences.put(e['taxon'],e['scaffold'],e['length'],seq,str(path)+'#'+token)


def run(cfg):
    AUTH_BLOCKED.clear()
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        request=dict(config=cfg,input_sha256=sha(cfg['input']))
        if (out/'request.json').exists():
            if json.loads((out/'request.json').read_text())!=request:raise ValueError('Resume requires the same inputs and configuration')
        else:write_json(out/'request.json',request)
        state=dict(started=now())
        def report(stage,**kw):
            state.update(updated=now(),stage=stage,**kw);write_json(out/'status.json',state);print(json.dumps(state),flush=True)
        with Path(cfg['input']).open() as f:
            reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames;original=list(reader)
        if cfg['protein_column'] not in fields:raise ValueError('Missing protein column')
        proteins={r[cfg['protein_column']] for r in original}
        if '' in proteins:raise ValueError('Empty protein ID')
        report('loading',requested_proteins=len(proteins),input_rows=len(original))
        mappings=MappingCache(cfg['mapping_cache'],cfg['cache_timeout_seconds'])
        sequences=ContigCache(cfg['sequence_database'],cfg['sequence_objects'],cfg['cache_timeout_seconds'])
        projects=ProjectCache(Path(cfg['project_cache']),readonly=True);projects.db.row_factory=sqlite3.Row
        work=sqlite3.connect(out/'state.sqlite');work.execute('create table if not exists failures(key text primary key,reason text,checked text)')
        def failure(key,reason):
            with work:work.execute('insert or replace into failures values (?,?,?)',(key,reason,now()))
        def links():
            data=defaultdict(dict)
            for protein in proteins:
                for r in mappings.db.execute('select * from relationships where provider=? and protein=? and quality="verified" and kind="original_scaffold"',('IMG',protein)):
                    data[protein][(r['taxon'],r['contig'],r['length'])]=dict(r)
            return data
        try:
            import_exports(cfg['prior_exports'],proteins,mappings,sequences,report,cfg['progress_interval'])
            existing=links();taxa=resolve_taxa(proteins,mappings,projects,cfg['catalogue'])
            if cfg.get('local_metadata_export'):
                from scripts.deepclust.providers.img.img_local_metadata import cache_export_mappings
                pending_local=proteins-set(existing)
                report('local_export_mapping',mapping_pending=len(pending_local))
                local=cache_export_mappings(pending_local,taxa,mappings,cfg['local_metadata_export'])
                report('local_export_mapping_finished',local_matched_proteins=len(local['matches']),
                    local_stored_proteins=local['stored'],local_ambiguous_proteins=local['ambiguous'])
                existing=links();taxa=resolve_taxa(proteins,mappings,projects,cfg['catalogue'])
            settings=json.loads(Path(cfg['mapping']['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
            unknown=[taxa[p] for p in sorted(proteins-set(existing))
                     if not taxa[p]['taxon'] and taxa[p]['reason']!='taxon_ambiguous']
            if unknown:
                report('discovering_taxa',taxon_discovery_pending=len(unknown))
                try:
                    discovery_failures={}
                    discovered=discover_taxa(cfg['mapping'],settings,unknown,mappings,failures=discovery_failures)
                    if 'browser_auth_required' in discovery_failures.values():AUTH_BLOCKED.set()
                    for row in unknown:
                        values=discovered[row['protein']]
                        row.update(taxon=next(iter(values)) if len(values)==1 else '',
                                   reason='' if len(values)==1 else 'taxon_ambiguous' if values else discovery_failures.get(row['protein'],'protein_not_returned_by_gene_search'))
                except Unresolved as error:
                    if error.reason=='browser_auth_required':AUTH_BLOCKED.set()
                    # Successful earlier search batches have already been cached.
                    for row in unknown:
                        values=mappings.taxa(row['protein'],row['native'])
                        row.update(taxon=next(iter(values)) if len(values)==1 else '',
                                   reason='taxon_ambiguous' if len(values)>1 else error.reason)
            pending=[]
            for p in sorted(proteins-set(existing)):
                row=taxa[p]
                if not row['taxon']:failure(p,row['reason']);continue
                old=work.execute('select reason from failures where key=?',(p,)).fetchone()
                if old and not cfg['retry_unresolved'] and old[0] not in (
                        'taxon_not_in_official_catalogues','taxon_required','protein_not_returned_by_gene_search',
                        'browser_auth_required','network_error','service_unavailable','server_application_error'):continue
                pending.append({k:row[k] for k in ['protein','native','taxon']})
            size=cfg['mapping']['mapping_batch_size'];report('mapping',mapping_pending=len(pending))
            with ThreadPoolExecutor(max_workers=cfg['mapping']['mapping_workers']) as pool:
                batches=[pending[i:i+size] for i in range(0,len(pending),size)]
                for results in pool.map(map_batch,[(cfg['mapping'],settings,b) for b in batches]):
                    for r in results:
                        if r.get('status')=='unmapped':failure(r['row']['protein'],r['reason'])
                    report('mapping',mapping_processed=state.get('mapping_processed',0)+len(results))
            existing=links();entries={}
            for rows in existing.values():
                for (taxon,scaffold,length),r in rows.items():
                    entries[(taxon,scaffold,length)]=dict(taxon=taxon,scaffold=scaffold,length=length,selection=taxon+' assembled '+scaffold)
            versions={};pending=[];report('checking_both_caches',mapped_proteins=len(existing),mapped_scaffolds=len(entries))
            for i,(key,entry) in enumerate(entries.items()):
                try:
                    seq=sequences.get(*key)
                    if seq is None:
                        seq=cached_sequence(projects.db,versions,entry)
                        if seq is not None:sequences.put(*key,seq,'verified_project_cache')
                    if seq is not None:
                        pass
                    else:pending.append(entry)
                except (ValueError,OSError) as e:failure('|'.join(map(str,key)),type(e).__name__)
                if i%cfg['progress_interval']==0:report('checking_both_caches',checked_scaffolds=i)
            report('downloading',download_pending=len(pending));size=cfg['export_batch_size']
            download=dict(cfg['download'],output=str(out/'downloads'));Path(download['output']).mkdir(exist_ok=True)
            with ThreadPoolExecutor(max_workers=cfg['download_workers']) as pool:
                batches=[pending[i:i+size] for i in range(0,len(pending),size)]
                for batch,values,error in pool.map(export_batch,[(download,b) for b in batches]):
                    if error:
                        for e in batch:failure('|'.join(map(str,(e['taxon'],e['scaffold'],e['length']))),error)
                    else:
                        bykey={(e['taxon'],e['scaffold']):e for e in batch}
                        for key,seq in values.items():
                            e=bykey[key];sequences.put(*key,e['length'],seq,'official_direct_scaffold_export')
                        for key,item in values.unavailable.items():
                            e=bykey[key];failure('|'.join(map(str,(*key,e['length']))),'provider_fasta_file_not_found')
                    report('downloading',download_processed=state.get('download_processed',0)+len(batch))
            scan_cached_sources(pending,projects,sequences,cfg['metadata_directory'],report)
            report('exporting_all_input_rows')
            failures=dict(work.execute('select key,reason from failures'));found={};errors={};counts=Counter();perprotein={};top=defaultdict(set)
            extra=['retrieval_status','retrieval_taxon','retrieval_scaffold','retrieval_length','retrieval_fasta_id','retrieval_sha256','retrieval_reason']
            if set(fields)&set(extra):raise ValueError('Input columns conflict with report columns')
            for p in proteins:
                records=[]
                for key,r in existing.get(p,{}).items():
                    if key not in found and key not in errors:
                        try:
                            seq=sequences.get(*key)
                            if seq:found[key]=seq
                            else:errors[key]=failures.get('|'.join(map(str,key)),'full_scaffold_not_retrieved')
                        except (ValueError,OSError) as e:errors[key]=type(e).__name__
                    if key in found:
                        seq=found[key];records.append(dict(retrieval_status='recovered',retrieval_taxon=key[0],retrieval_scaffold=key[1],retrieval_length=key[2],retrieval_fasta_id=key[0]+'|'+key[1],retrieval_sha256=hashlib.sha256(seq.encode()).hexdigest(),retrieval_reason=''));top[key].add(p)
                    else:records.append(dict(retrieval_status='unresolved',retrieval_taxon=key[0],retrieval_scaffold=key[1],retrieval_length=key[2],retrieval_reason=errors[key]))
                if not records:records=[dict(retrieval_status='unresolved',retrieval_reason=failures.get(p,'official_mapping_not_found'))]
                perprotein[p]=records;counts['recovered' if any(r['retrieval_status']=='recovered' for r in records) else 'unresolved']+=1
            with (out/'protein_to_contig.tsv.partial').open('w') as f,(out/'unresolved.tsv.partial').open('w') as u:
                a=csv.DictWriter(f,fields+extra,delimiter='\t');b=csv.DictWriter(u,fields+extra,delimiter='\t');a.writeheader();b.writeheader()
                for row in original:
                    for r in perprotein[row[cfg['protein_column']]]:
                        a.writerow(dict(row,**r))
                        if r['retrieval_status']=='unresolved':b.writerow(dict(row,**r))
            for name in ['protein_to_contig.tsv','unresolved.tsv']:(out/(name+'.partial')).replace(out/name)
            with (out/'full_contigs.fna.partial').open('w') as f:
                for (taxon,scaffold,length),seq in sorted(found.items()):
                    f.write('>'+taxon+'|'+scaffold+'\n')
                    for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')
            (out/'full_contigs.fna.partial').replace(out/'full_contigs.fna')
            summary=dict(completed=now(),requested_proteins=len(proteins),recovered_proteins=counts['recovered'],unresolved_proteins=counts['unresolved'],full_scaffolds=len(found),input_rows=len(original),all_inputs_accounted_for=sum(counts.values())==len(proteins),translation_performed=False,top_scaffolds=[dict(taxon=k[0],scaffold=k[1],length=k[2],proteins=len(v)) for k,v in sorted(top.items(),key=lambda x:(-len(x[1]),x[0]))[:cfg['top_scaffolds']]],outputs={name:sha(out/name) for name in ['protein_to_contig.tsv','unresolved.tsv','full_contigs.fna']})
            write_json(out/'completion.json',summary);report('finished',**summary)
        except Exception as error:
            report('stopped_on_problem',failure=type(error).__name__)
            raise
        finally:work.close();projects.db.close();sequences.close();mappings.close()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);args=p.parse_args();run(json.loads(args.config.read_text()))
