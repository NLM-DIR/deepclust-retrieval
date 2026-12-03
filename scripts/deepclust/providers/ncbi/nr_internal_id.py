#!/usr/bin/env python3
"""NR retrieval: public IPG first, then internal mapping; retain their union.

The supplied connection script is parsed only for its existing -P credential;
it is never executed. Credentials are excluded from receipts and command logs.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from scripts.deepclust.common.script_config import ArgumentParser,default_value
from pathlib import Path
from types import SimpleNamespace
from collections import Counter
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED
import csv
import fcntl
import hashlib
import io
import json
import re
import shlex
import subprocess
from scripts.deepclust.common.nucleotide_common import (Runner,Client,Unresolved,fasta_records,validate_nucleotide,
                               now,write_json,map_nr_public,nucleotide_accession)


def error_text(error):
    # TimeoutExpired and CalledProcessError include argv, which can hold the SQL password.
    if isinstance(error,subprocess.TimeoutExpired):return 'External request timed out after '+str(error.timeout)+' seconds'
    if isinstance(error,subprocess.CalledProcessError):return 'External command failed with exit '+str(error.returncode)
    return type(error).__name__+': '+str(error)


def make_query(accessions, id_database='{{site.ncbi.id_database}}', links_database='{{site.ncbi.links_database}}'):
    for database in (id_database, links_database):
        if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*',database) and not database.startswith('{{site.'):
            raise ValueError('Invalid database identifier')
    predicates=[]
    for accession in accessions:
        if not re.fullmatch(r'WP_\d+\.\d+',accession):raise ValueError('Expected versioned WP accession: '+accession)
        base,version=accession.rsplit('.',1)
        predicates.append("(p.OSLT='"+base+"' and pg.sequence_version="+version+")")
    if not predicates:raise ValueError('No accessions supplied')
    return '''select p.OSLT,pg.sequence_version,n.wp_gi,n.nuc_gi,s.OSLT,ng.sequence_version,ng.length,n.state,n.update_date,n.biosample
from '''+id_database+'''..SeqId p,'''+id_database+'''..GI pg,'''+links_database+'''..NucWPLinks n,'''+id_database+'''..SeqId s,'''+id_database+'''..GI ng
where ('''+ ' or '.join(predicates)+''') and p.gi=pg.gi and p.gi=n.wp_gi
and n.nuc_gi=s.gi and s.is_primary>0 and s.gi=ng.gi
go -m bcp
'''


def parse_rows(text):
    rows=[]
    for line in text.splitlines():
        if not line.strip():continue
        values=[x.strip() for x in line.split('|')]
        if len(values)!=11 or not re.fullmatch(r'WP_\d+',values[0]):raise ValueError('Unexpected database result: '+line[:200])
        if not all(values[i].isdigit() for i in [1,2,3,5,6,7]):raise ValueError('Invalid database numeric fields')
        rows.append(dict(protein_accession=values[0]+'.'+values[1],protein_gi=values[2],
            nucleotide_gi=values[3],nucleotide_accession=values[4]+'.'+values[5],
            nucleotide_length=int(values[6]),link_state=int(values[7]),link_update_date=values[8],biosample=values[9]))
    return rows


def parse_full_record(text,accession,length):
    records=list(fasta_records(io.StringIO(text)))
    if len(records)!=1:raise ValueError('Expected one full nucleotide FASTA record')
    header,sequence=records[0]
    if accession not in set(header.split()[0].split('|')):raise ValueError('Nucleotide accession/version differs from mapping')
    validate_nucleotide(sequence)
    if length is not None and len(sequence)!=int(length):raise ValueError('Nucleotide length differs from mapping metadata')
    return header,sequence


def cached_record(args,row,public_client=None):
    accession=row['nucleotide_accession'];folder=args.cache/'nucleotides';folder.mkdir(parents=True,exist_ok=True)
    path=folder/(accession+'.fna');receipt=folder/(accession+'.json');cached=False
    with (folder/(accession+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        existing=getattr(args,'existing_records',{}).get(accession)
        if not path.exists() and existing:
            text=Path(existing['path']).read_text()
            header,sequence=parse_full_record(text,accession,row.get('nucleotide_length'))
            if hashlib.sha256(sequence.encode()).hexdigest()!=existing['sha256']:
                raise ValueError('Existing run nucleotide checksum differs')
            partial=folder/(accession+'.fna.partial');partial.write_text(text)
            write_json(receipt,dict(accession=accession,length=len(sequence),
                file_sha256=hashlib.sha256(partial.read_bytes()).hexdigest(),fetched=now(),
                method='existing_verified_run_record',source_url=existing['metadata'].get('source_url',''),
                adopted_from=existing['path'],original_evidence=existing['metadata'].get('evidence','')))
            partial.replace(path)
        if path.exists():
            metadata=json.loads(receipt.read_text())
            if metadata['file_sha256']!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('Cached nucleotide checksum differs')
            header,sequence=parse_full_record(path.read_text(),accession,row.get('nucleotide_length'))
            cached=True
        else:
            partial=folder/(accession+'.fna.partial');attempts=[]
            cmd=[str(args.fetcher),'-id',accession,'-t','5','-c','1','-display-gi','false',
                 '-conffile',str(args.fetcher_config),'-o',str(partial),'-logfile',str(folder/(accession+'.fetch.log'))]
            try:
                process=subprocess.run(cmd,cwd=folder,capture_output=True,text=True,timeout=args.fetch_timeout)
                (folder/(accession+'.fetch.stderr')).write_text(process.stderr)
                if process.returncode:raise RuntimeError('Internal sequence fetch exit '+str(process.returncode)+'; see accession fetch log')
                header,sequence=parse_full_record(partial.read_text(),accession,row.get('nucleotide_length'))
                method='internal_idfetch';source_url='ncbi-internal-id2://'+accession
                attempts.append(dict(method=method,status='success'))
            except Exception as internal_error:
                attempts.append(dict(method='internal_idfetch',status='failed',reason=error_text(internal_error)))
                if public_client is None:
                    write_json(folder/(accession+'.failure.json'),dict(updated=now(),attempts=attempts))
                    raise
                try:
                    record=nucleotide_accession(public_client,accession)
                    text='>'+record['header']+'\n'+record['sequence']+'\n'
                    header,sequence=parse_full_record(text,accession,row.get('nucleotide_length'))
                    partial.write_text(text);method='public_nuccore_EFetch';source_url=record['source_url']
                    attempts.append(dict(method=method,status='success'))
                except Exception as public_error:
                    attempts.append(dict(method='public_nuccore_EFetch',status='failed',reason=error_text(public_error)))
                    write_json(folder/(accession+'.failure.json'),dict(updated=now(),attempts=attempts))
                    raise Unresolved('internal_and_public_nucleotide_retrieval_failed',
                        accession+': internal retrieval: '+error_text(internal_error)+'; public retrieval: '+error_text(public_error)) from public_error
            metadata=dict(accession=accession,nucleotide_gi=row.get('nucleotide_gi'),length=len(sequence),
                file_sha256=hashlib.sha256(partial.read_bytes()).hexdigest(),fetched=now(),
                method=method,source_url=source_url,attempts=attempts,fetcher=str(args.fetcher),config_path=str(args.fetcher_config))
            write_json(receipt,metadata)
            partial.replace(path)
    internal='protein_gi' in row
    mapping_method='internal_NucWPLinks' if internal else 'public_official_protein_links'
    mapping_url=('ncbi-internal-id://'+args.server+'/'+getattr(args,'links_database','{{site.ncbi.links_database}}')+'/NucWPLinks/'+row['protein_gi']+'/'+row['nucleotide_gi']
                 if internal else row.get('elink_url') or row.get('ipg_url') or row.get('protein_record_url'))
    return dict(nucleotide_id=accession,header=header,sequence=sequence,
        source_url=metadata.get('source_url','ncbi-internal-id2://'+accession),
        evidence='NCBI_internal_NucWPLinks' if internal else row['evidence'],sequence_kind='full_nucleotide_record',
        mapping_method=mapping_method,mapping_source_url=mapping_url,mapping_record=row,
        retrieval_method=metadata['method'],retrieval_from_cache=cached,
        retrieval_attempts=metadata.get('attempts',[]),nucleotide_cache_receipt=str(receipt))


def internal_links(args,accessions,retain_query_files=True):
    links={a:[] for a in accessions};errors={};all_rows=[]
    supported=[a for a in accessions if re.fullmatch(r'WP_\d+\.\d+',a)]
    try:
        match=re.search(r'(?<!\w)-P\s+([^\n|]+)',args.connection_script.read_text())
        if not match:raise ValueError('Existing connection script has no -P credential')
        password=shlex.split(match[1])[0]
    except Exception as error:
        return links,{a:error_text(error) for a in supported},all_rows
    for offset in range(0,len(supported),args.batch_size):
        batch=supported[offset:offset+args.batch_size];sql=make_query(batch,args.database,args.links_database);stem=args.output/('query_'+str(offset))
        if retain_query_files:stem.with_suffix('.sql').write_text(sql)
        try:
            process=subprocess.run([str(args.sql_client),'-S',args.server,'-D',args.database,'-U',args.user,'-P',password],
                input=sql,text=True,capture_output=True,timeout=args.query_timeout)
            if retain_query_files:
                stem.with_suffix('.stdout').write_text(process.stdout);stem.with_suffix('.stderr').write_text(process.stderr)
            if process.returncode or process.stderr.strip():raise RuntimeError('Internal ID query failed')
            rows=parse_rows(process.stdout)
            if any(row['protein_accession'] not in batch for row in rows):raise ValueError('Database returned an unrequested protein version')
            for row in rows:links[row['protein_accession']].append(row)
            all_rows.extend(rows)
        except Exception as error:
            for accession in batch:errors[accession]=error_text(error)
    return links,errors,all_rows


def public_mapping_result(args, accession, expected):
    """Finish public mapping before the internal mapping phase; retain errors distinctly."""
    client=Client(args.public_cache)
    try:
        rows=map_nr_public(client,'NR_'+accession,expected)
        errors=[error for row in rows for error in row.get('public_mapping_errors',[])]
        return dict(rows=rows,status='found' if rows else 'no_links',reason='',
                    complete=not errors,errors=errors)
    except Exception as error:
        status=error.reason if isinstance(error,Unresolved) else 'mapping_request_error'
        return dict(rows=[],status=status,
            reason=error.detail if isinstance(error,Unresolved) else error_text(error),
            complete=status in {'no_coded_by_ipg_or_elink_mapping','suppressed_protein_no_nucleotide_mapping'},errors=[])
    finally:
        client.session.close()


def resolve_protein(args,accession,expected,rows,internal_error=None,public_result=None):
    # run() supplies the already completed public phase; standalone callers also query it.
    public = public_result if public_result is not None else public_mapping_result(args,accession,expected)
    client=Client(args.public_cache)
    attempts=[dict(method='public_mapping',status=public['status'],links=len(public['rows']),
                   reason=public['reason'],errors=public['errors']),
              dict(method='internal_mapping',status='error' if internal_error else 'found' if rows else 'no_links',
                   links=len(rows),reason=internal_error or '')]
    complete=public['complete'] and not internal_error
    all_rows={}
    for row in [*rows,*public['rows']]:
        all_rows.setdefault(row['nucleotide_accession'],[]).append(row)
    records=[];failures=[]
    for identifier,observations in all_rows.items():
        try:
            lengths={row['nucleotide_length'] for row in observations if row.get('nucleotide_length') is not None}
            if len(lengths)>1:raise ValueError('Conflicting lengths for the same nucleotide accession/version')
            # Fetch each exact accession/version once, while retaining every source observation.
            record=cached_record(args,observations[0],client)
            methods=sorted({'internal_NucWPLinks' if 'protein_gi' in row else 'public_official_protein_links'
                            for row in observations})
            record.update(mapping_records=observations,mapping_methods=methods,
                          mapping_method='+'.join(methods),mapping_complete=complete,
                          mapping_policy='public_IPG_then_internal_ID_union_v1')
            records.append(record)
        except Exception as error:
            failures.append(identifier+': '+(error.detail if isinstance(error,Unresolved) else error_text(error)))
    if not complete:
        failures.append('Mapping census incomplete: '+('; '.join(filter(None,[public['reason'],internal_error]))
                        or 'IPG request failed; see mapping attempts'))
    if not all_rows:
        status=public['status'] if public['status'] not in {'found','no_links'} else 'no_nucleotide_mapping'
        reason='Public mapping: '+public['reason']+'; internal mapping: '+(internal_error or 'no supported relationship')
    else:
        status='partially_downloaded' if records and failures else 'nucleotide_retrieval_error' if failures else 'downloaded'
        reason='; '.join(failures)
    methods=sorted({method for r in records for method in r['mapping_methods']})
    client.session.close()
    return dict(protein_accession=accession,status=status,reason=reason,records=records,
                mapping_method='+'.join(methods) or 'public_then_internal',mapping_attempts=attempts,
                mapping_complete=bool(complete),mapping_order=['public_IPG','internal_ID'])


def export_hits(runner,target):
    source=runner.directory/'hits.tsv'
    extra=['nr_retrieval_status','nr_failure_reason','nr_nucleotide_id','nr_nucleotide_length','nr_evidence','nr_mapping_method','nr_retrieval_method']
    with source.open() as inp,target.open('w') as out:
        reader=csv.DictReader(inp,delimiter='\t')
        if set(extra)&set(reader.fieldnames):raise ValueError('Output column collision')
        writer=csv.DictWriter(out,reader.fieldnames+extra,delimiter='\t',lineterminator='\n');writer.writeheader()
        for row in reader:
            status,detail,records=runner.db.execute('SELECT status,detail,records FROM tasks WHERE protein=?',(row['member_id'],)).fetchone()
            for record in json.loads(records) or [{}]:
                writer.writerow(dict(row,nr_retrieval_status=status,nr_failure_reason=detail if status!='downloaded' else '',
                    nr_nucleotide_id=record.get('nucleotide_id',''),nr_nucleotide_length=record.get('length',''),nr_evidence=record.get('evidence',''),
                    nr_mapping_method=record.get('mapping_method',''),nr_retrieval_method=record.get('retrieval_method','')))


def run(args):
    args.output.mkdir(parents=True,exist_ok=True)
    accessions=list(dict.fromkeys(x.strip().removeprefix('NR_') for x in args.accessions.read_text().splitlines() if x.strip()))
    if not accessions:raise ValueError('No accessions supplied')
    if any(not re.fullmatch(r'[A-Z][A-Z_]*\d+\.\d+',a) for a in accessions):raise ValueError('Expected versioned protein accessions')
    runner=Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.public_cache,accessions_only=getattr(args,'accessions_only',False)),'nr');runner.seed()
    expected={};input_ids={}
    for protein,sequence in runner.db.execute('SELECT protein,expected FROM tasks'):
        accession=protein.removeprefix('NR_')
        if accession in expected and expected[accession]!=sequence:raise ValueError('Conflicting input sequences for '+accession)
        expected[accession]=sequence;input_ids.setdefault(accession,[]).append(protein)
    args.existing_records={identifier:dict(path=path,sha256=sha256,metadata=json.loads(metadata))
        for identifier,path,sha256,metadata in runner.db.execute('SELECT id,path,sha256,metadata FROM contigs')}
    if any(a not in expected for a in accessions):raise ValueError('An accession is absent from the supplied run')
    write_json(args.output/'status.json',dict(updated=now(),stage='public_IPG_mapping',total=len(accessions)))
    public_results={}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for accession,result in zip(accessions,pool.map(lambda a:public_mapping_result(args,a,expected[a]),accessions)):
            public_results[accession]=result
            write_json(args.output/'status.json',dict(updated=now(),stage='public_IPG_mapping',
                processed=len(public_results),total=len(accessions)))
    write_json(args.output/'public_mapping.json',public_results)
    write_json(args.output/'status.json',dict(updated=now(),stage='internal_mapping',total=len(accessions)))
    links,mapping_errors,rows=internal_links(args,accessions)
    fields=['protein_accession','protein_gi','nucleotide_gi','nucleotide_accession','nucleotide_length','link_state','link_update_date','biosample']
    with (args.output/'internal_nucleotide_links.tsv').open('w') as out:
        writer=csv.DictWriter(out,fields,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(rows)
    plan=dict(requested=len(accessions),internally_mapped=sum(bool(v) for v in links.values()),
              public_mapping_checked=len(public_results),publicly_mapped=sum(bool(r['rows']) for r in public_results.values()),internal_mapping_errors=len(mapping_errors),
              internal_relationships=len(rows),unique_internal_nucleotides=len({r['nucleotide_accession'] for r in rows}))
    write_json(args.output/'mapping_plan.json',plan);print(now(),json.dumps(plan),flush=True)
    outcomes=[];successful_ids=set();mapping_methods=Counter();retrieval_methods=Counter()
    inputs=iter(accessions)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pending={}
        def fill():
            while len(pending)<args.workers:
                try:accession=next(inputs)
                except StopIteration:break
                task=pool.submit(resolve_protein,args,accession,expected[accession],links[accession],mapping_errors.get(accession),public_results[accession])
                pending[task]=accession
        fill()
        while pending:
            done,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in done:
                accession=pending.pop(future)
                try:outcome=future.result()
                except Exception as error:outcome=dict(protein_accession=accession,status='worker_error',reason=error_text(error),records=[],mapping_method='',mapping_attempts=[],mapping_complete=False,mapping_order=['public_IPG','internal_ID'])
                records=outcome.pop('records')
                if args.update_run:
                    records=[runner.store(dict(record)) for record in records]
                    for protein in input_ids[accession]:
                        runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                            (outcome['status'],outcome['reason'],json.dumps(records),protein))
                    runner.db.commit()
                successful_ids.update(r['nucleotide_id'] for r in records)
                mapping_methods[outcome['mapping_method']]+=1
                retrieval_methods.update(r['retrieval_method'] for r in records)
                outcome.update(nucleotide_records=len(records),nucleotide_accessions=';'.join(r['nucleotide_id'] for r in records),
                               retrieval_methods=';'.join(sorted({r['retrieval_method'] for r in records})))
                outcomes.append(outcome)
                write_json(args.output/'status.json',dict(updated=now(),stage='retrieving',processed=len(outcomes),total=len(accessions),
                    counts=dict(Counter(r['status'] for r in outcomes)),mapping_methods=dict(mapping_methods),retrieval_methods=dict(retrieval_methods)))
                print(now(),accession,outcome['status'],outcome['reason'],flush=True)
            fill()
    with (args.output/'retrieval_report.tsv').open('w') as out:
        writer=csv.DictWriter(out,list(outcomes[0]),delimiter='\t',lineterminator='\n');writer.writeheader()
        for outcome in outcomes:writer.writerow(dict(outcome,mapping_attempts=json.dumps(outcome['mapping_attempts'])))
    if args.update_run:
        runner.export();runner.snapshot(running=False)
        export_hits(runner,runner.directory/'hits_with_nucleotides.tsv')
    with (args.output/'recovered_full_contigs.fna').open('w') as out:
        for accession in sorted(successful_ids):out.write((args.cache/'nucleotides'/(accession+'.fna')).read_text())
    summary=dict(updated=now(),requested_proteins=len(accessions),internally_linked_proteins=sum(bool(v) for v in links.values()),
        internal_relationships=len(rows),retrieved_proteins=sum(r['status']=='downloaded' for r in outcomes),
        proteins_with_nucleotides=sum(r['nucleotide_records']>0 for r in outcomes),unique_full_nucleotide_records=len(successful_ids),
        counts=dict(Counter(r['status'] for r in outcomes)),mapping_methods=dict(mapping_methods),retrieval_methods=dict(retrieval_methods),
        source_state_updated=args.update_run,link_states=dict(Counter(str(r['link_state']) for r in rows)),
        mapping_order=['public_IPG','internal_ID'],mapping_policy='union_of_public_and_internal_links',
        retrieval_order=['validated_cache','internal_full_record_retrieval','public_full_record_retrieval_if_needed'])
    write_json(args.output/'summary.json',summary);write_json(args.output/'status.json',dict(stage='finished',**summary));print(json.dumps(summary),flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    for name in ['root','accessions','cache','public-cache','output','connection-script','sql-client','fetcher','fetcher-config']:
        p.add_argument('--'+name,type=Path,required=True)
    for name in ['server','database','links-database','user']:p.add_argument('--'+name)
    p.add_argument('--site-config',type=Path,help='Local site settings; explicit flags take precedence')
    for name in ['batch-size','query-timeout','fetch-timeout','workers']:p.add_argument('--'+name,type=int,default=default_value(__file__,name.replace('-','_')))
    p.add_argument('--update-run',action='store_true',help='Publish recovered records and task status into the supplied NR run')
    p.add_argument('--accessions-only',action='store_true',help='The prepared input contains IDs without amino-acid sequences')
    args=p.parse_args()
    if args.site_config:
        site=json.loads(args.site_config.read_text())
        for name,section,key in [('server','hosts','id_server'),('database','ncbi','id_database'),('links_database','ncbi','links_database'),('user','ncbi','user')]:
            if getattr(args,name) is None:setattr(args,name,site[section][key])
    for name in ['server','database','links_database','user']:
        value=getattr(args,name)
        if not value or value.startswith('YOUR_') or '{{site.' in value:
            p.error('--'+name.replace('_','-')+' or a filled --site-config is required')
    if min(args.batch_size,args.query_timeout,args.fetch_timeout,args.workers)<1:p.error('Batch size/timeouts/workers must be positive')
    with (args.root/'nr/worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);run(args)

if __name__=='__main__':main()
