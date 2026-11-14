#!/usr/bin/env python3
"""Audit NR nucleotide links, including WP proteins absent from IPG report rows.

Read-only against source task state. Request cache and audit exports are separate.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import csv
from collections import Counter
import fcntl
import io
import json
from pathlib import Path
import sqlite3
import urllib.parse
import xml.etree.ElementTree as ET

from scripts.deepclust.common.nucleotide_common import Client, now, write_json, nucleotide_accession, validate_nucleotide
from scripts.deepclust.providers.metaclust.metaclust_genbank import fetch_url


from scripts.deepclust.providers.ncbi.ncbi_protein_links import ipg_rows, single_ipg_links, validate_protein, elink_rows


def summary_url(accessions):
    return source_setting(__file__,'ESUMMARY') + urllib.parse.urlencode(dict(
        db='nuccore',id=','.join(accessions),retmode='json',tool='deepclust_contigs',
        email=source_setting('nucleotide_common.py','CONTACT_EMAIL')))


def verify_summaries(payload, requested):
    result = payload.get('result',{})
    if 'uids' not in result:
        raise ValueError('Invalid nucleotide ESummary response: ' + str(payload)[:200])
    output = {}
    for uid in result['uids']:
        row = result[uid]
        accession = row.get('accessionversion','')
        if accession in requested and int(row.get('slen',0)) > 0:
            output[accession] = dict(uid=uid, accession=accession,
                length=int(row['slen']), title=row.get('title',''),
                status=row.get('status',''), replacedby=row.get('replacedby',''))
    return output


def run(args):
    args.output.mkdir(parents=True,exist_ok=True)
    client = Client(args.cache)
    db = sqlite3.connect('file:' + str((args.root/'nr/state.sqlite').resolve())+'?mode=ro',uri=True)
    tasks = [dict(protein_id=p,accession=p.removeprefix('NR_'),expected=e,
                  previous_status=s,previous_detail=d,previous_records=json.loads(r))
             for p,e,s,d,r in db.execute('SELECT protein,expected,status,detail,records FROM tasks ORDER BY priority')]
    db.close()
    pending = [x for x in tasks if x['previous_status']!='downloaded']
    links = {}; errors = {}; comments = {}; urls = {}
    def progress(stage,**extra):
        value=dict(updated=now(),stage=stage,total=len(tasks),to_investigate=len(pending),
                   mapped_proteins=len(links),errors=len(errors),**extra)
        write_json(args.output/'status.json',value);print(json.dumps(value),flush=True)
    progress('protein_validation')
    for task in pending:
        acc = task['accession']
        try:
            comments[acc] = validate_protein(client.text(fetch_url([acc],'xml')),acc,task['expected'])
        except Exception as error:
            errors[acc] = 'protein_validation: '+repr(error)
    protein_status={}
    for offset in range(0,len(pending),args.summary_batch_size):
        batch=[row['accession'] for row in pending[offset:offset+args.summary_batch_size]]
        payload=client.json(summary_url(batch).replace('db=nuccore','db=protein'))
        result=payload.get('result',{})
        if 'uids' not in result:raise ValueError('Invalid protein ESummary response')
        for uid in result['uids']:
            record=result[uid];acc=record.get('accessionversion')
            if acc in batch:protein_status[acc]=record
    write_json(args.output/'protein_record_status.json',protein_status)
    valid = [x['accession'] for x in pending if x['accession'] not in errors]
    for offset in range(0,len(valid),args.batch_size):
        batch = valid[offset:offset+args.batch_size]
        url=fetch_url(batch,'ipg')
        try:
            rows=ipg_rows(client.text(url))
            for accession in batch:
                matches=[r for r in rows if r['Protein']==accession]
                if matches:
                    links[accession]=matches;urls[accession]=url
        except Exception as error:
            # Per-accession requests below isolate batch errors and disambiguate groups.
            write_json(args.output/f'batch_error_{offset}.json',dict(accessions=batch,error=repr(error)))
        progress('batch_ipg',processed=min(offset+len(batch),len(valid)))
    no_links = {}
    for index,accession in enumerate([a for a in valid if a not in links],1):
        url=fetch_url([accession],'ipg')
        try:
            rows=single_ipg_links(client.text(url))
            if rows:links[accession]=rows;urls[accession]=url
            else:no_links[accession]='IPG report contains no nucleotide-linked rows'
        except Exception as error:
            # Empty server replies and transport/schema errors never establish absence.
            errors[accession]='single_ipg: '+repr(error)
        progress('single_accession_ipg',processed=index)
    verified={};nucleotide_errors={}
    for index,accession in enumerate([a for a in valid if a not in links],1):
        url=source_setting(__file__,'ELINK')+urllib.parse.urlencode(dict(
            dbfrom='protein',db='nuccore',id=accession,retmode='xml',
            tool='deepclust_contigs',email=source_setting('nucleotide_common.py','CONTACT_EMAIL')))
        try:
            targets=elink_rows(client.text(url))
            if targets:
                summary=client.json(summary_url(sorted(targets)))
                result=summary.get('result',{})
                if not result.get('uids'):raise ValueError('Linked nucleotide UID metadata unavailable')
                matches=[]
                for uid in result['uids']:
                    entry=result[uid];nuc=entry.get('accessionversion','')
                    if not nuc or int(entry.get('slen',0))<1:continue
                    matches.append({'Id':'','Protein':accession,'Nucleotide Accession':nuc,
                                    'Evidence':'NCBI_protein_nuccore_ELink','Link URL':url,
                                    'Link names':';'.join(targets.get(uid,[]))})
                if not matches:raise ValueError('No versioned nucleotide record from ELink targets')
                links[accession]=matches;urls[accession]=url
                verified.update(verify_summaries(summary,{r['Nucleotide Accession'] for r in matches}))
        except Exception as error:errors[accession]='elink: '+repr(error)
        progress('direct_protein_nucleotide_links',processed=index)
    all_nucs=sorted({r['Nucleotide Accession'] for rows in links.values() for r in rows})
    for offset in range(0,len(all_nucs),args.summary_batch_size):
        batch=all_nucs[offset:offset+args.summary_batch_size]
        try:
            verified.update(verify_summaries(client.json(summary_url(batch)),set(batch)))
        except Exception as error:
            for accession in batch:nucleotide_errors[accession]=repr(error)
        progress('nucleotide_record_verification',nucleotide_total=len(all_nucs),
                 nucleotide_checked=min(offset+len(batch),len(all_nucs)),nucleotide_verified=len(verified))
    # Some WGS contigs are retrievable by EFetch but absent from ESummary.
    # Check the actual complete FASTA before reporting failed verification.
    fasta_verified=0
    for index,accession in enumerate([n for n in all_nucs if n not in verified],1):
        try:
            record=nucleotide_accession(client,accession)
            if record['nucleotide_id']!=accession:
                raise ValueError('EFetch returned a different nucleotide accession/version')
            validate_nucleotide(record['sequence'])
            verified[accession]=dict(accession=accession,length=len(record['sequence']),
                title=record['header'],verification_method='complete_nucleotide_FASTA',
                source_url=record['source_url'])
            nucleotide_errors.pop(accession,None);fasta_verified+=1
        except Exception as error:nucleotide_errors[accession]=repr(error)
        progress('full_FASTA_verification_fallback',processed=index,nucleotide_verified=len(verified))
    # Save complete official rows; retain multiple loci on the same nucleotide.
    fields=['protein_id','requested_accession','ipg_id','linked_protein_accession',
            'nucleotide_accession','start','stop','strand','assembly','source',
            'mapping_method','nucleotide_verified','nucleotide_length','nucleotide_status','ipg_url']
    with (args.output/'official_nucleotide_links.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fields,delimiter='\t',lineterminator='\n');writer.writeheader()
        for acc,rows in links.items():
            for row in rows:
                nuc=row['Nucleotide Accession'];info=verified.get(nuc,{})
                writer.writerow(dict(protein_id='NR_'+acc,requested_accession=acc,ipg_id=row['Id'],
                    linked_protein_accession=row['Protein'],nucleotide_accession=nuc,
                    start=row.get('Start',''),stop=row.get('Stop',''),strand=row.get('Strand',''),
                    assembly=row.get('Assembly',''),source=row.get('Source',''),
                    mapping_method=row.get('Evidence') or ('IPG_exact_protein_row' if row['Protein']==acc else 'single_accession_official_IPG_group'),
                    nucleotide_verified=bool(info),nucleotide_length=info.get('length',''),
                    nucleotide_status=info.get('status',''),ipg_url=urls[acc]))
    write_json(args.output/'nucleotide_records.json',dict(records=verified,errors=nucleotide_errors))
    report=[]
    for task in tasks:
        acc=task['accession'];rows=links.get(acc,[])
        nucs=sorted({r['Nucleotide Accession'] for r in rows})
        good=[n for n in nucs if n in verified]
        if task['previous_status']=='downloaded':
            status='previously_retrieved';reason='Full nucleotide FASTA already stored'
            nucs=sorted({r['nucleotide_id'] for r in task['previous_records']})
        elif acc in errors:status='check_error';reason=errors[acc]
        elif good:status='nucleotide_found';reason='Official IPG link and exact-version nucleotide record verified'
        elif nucs:
            status='nucleotide_link_found_verification_incomplete'
            reason='Official link found; exact-version nuccore record not verified'
        else:
            status='no_nucleotide_link_found'
            reason='No nucleotide accession in single-accession IPG report or direct protein-nuccore ELink'
            if protein_status.get(acc,{}).get('comment'):
                reason+='; NCBI: '+protein_status[acc]['comment']
        report.append(dict(protein_id=task['protein_id'],protein_accession=acc,
            previous_status=task['previous_status'],status=status,reason=reason,
            nucleotide_count=len(nucs),verified_nucleotide_count=len(good),
            nucleotide_accessions=';'.join(nucs),ncbi_protein_status=protein_status.get(acc,{}).get('status',''),
            ncbi_protein_status_comment=protein_status.get(acc,{}).get('comment',''),
            organism=protein_status.get(acc,{}).get('organism',''),protein_comment=comments.get(acc,'')))
    def export(path,rows,fields):
        with path.open('w') as f:
            w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    fields=list(report[0]) if report else ['protein_id','status','reason']
    export(args.output/'all_protein_accessions.tsv',report,fields)
    missing=[r for r in report if r['status']=='no_nucleotide_link_found']
    incomplete=[r for r in report if r['status'] in {'check_error','nucleotide_link_found_verification_incomplete'}]
    export(args.output/'no_nucleotide_found.tsv',missing,fields)
    export(args.output/'incomplete_checks.tsv',incomplete,fields)
    (args.output/'no_nucleotide_found.accessions.txt').write_text(''.join(r['protein_accession']+'\n' for r in missing))
    by_id={r['protein_id']:r for r in report}
    hits=args.root/'nr/hits.tsv'
    if hits.exists():
        with hits.open() as f,(args.output/'hits_with_audit.tsv').open('w') as out:
            reader=csv.DictReader(f,delimiter='\t');extra=['nr_audit_status','nr_audit_reason','nr_nucleotide_accessions']
            if set(extra)&set(reader.fieldnames):raise ValueError('Audit column collision')
            writer=csv.DictWriter(out,reader.fieldnames+extra,delimiter='\t',lineterminator='\n');writer.writeheader()
            for row in reader:
                audit=by_id[row['member_id']]
                writer.writerow(dict(row,nr_audit_status=audit['status'],nr_audit_reason=audit['reason'],
                                     nr_nucleotide_accessions=audit['nucleotide_accessions']))
    summary=dict(updated=now(),total_proteins=len(tasks),previously_retrieved=len(tasks)-len(pending),
        investigated=len(pending),counts=dict(Counter(r['status'] for r in report)),
        newly_linked_proteins=len(links),new_unique_nucleotide_accessions=len(all_nucs),
        verified_new_unique_nucleotide_accessions=len(verified),no_nucleotide_found=len(missing),
        incomplete_checks=len(incomplete),source_state_modified=False,
        complete_FASTAs_verified_by_fallback=fasta_verified,
        note='Links checked against nuccore metadata, with complete FASTA fallback for unindexed records; source task state unchanged.')
    write_json(args.output/'summary.json',summary);progress('finished',summary=summary)
    return summary


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True,help='Prepared nucleotide_by_db directory')
    parser.add_argument('--cache',type=Path,required=True,help='Request-cache parent (contains cache/); existing run root reuses prior requests')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--batch-size',type=int,default=default_value(__file__,'batch_size'))
    parser.add_argument('--summary-batch-size',type=int,default=default_value(__file__,'summary_batch_size'))
    args=parser.parse_args()
    if min(args.batch_size,args.summary_batch_size)<1:parser.error('Batch sizes must be positive')
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'audit.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);run(args)

if __name__=='__main__':main()
