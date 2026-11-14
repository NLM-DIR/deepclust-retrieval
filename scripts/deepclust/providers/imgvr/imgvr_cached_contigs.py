#!/usr/bin/env python3
"""Cache-only batch IMG gene -> IMG/VR UViG -> nucleotide FASTA retrieval."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from collections import Counter, defaultdict
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import signal
import subprocess
import time
from types import SimpleNamespace

import duckdb
import pyarrow as pa

from scripts.deepclust.providers.img.img_project_cache import digest_file
from scripts.deepclust.common.nucleotide_common import jgi_native, now, write_json
from scripts.deepclust.common.script_config import ArgumentParser, default_value


EXTRA=['imgvr_status','imgvr_native_gene','imgvr_uvig','imgvr_taxon','imgvr_identifier_class',
       'imgvr_taxon_ambiguous','imgvr_contig_ambiguous','imgvr_record_id','imgvr_original_scaffold','imgvr_original_coordinates',
       'imgvr_topology','imgvr_sequence_kind','imgvr_length','imgvr_sequence_sha256',
       'imgvr_exported','imgvr_source_file_id','imgvr_release','imgvr_reason']


def read_input(args):
    if args.accessions:
        fields=[args.protein_column]
        def read_rows():
            with args.accessions.open() as f:
                for line in f:
                    if line.strip() and not line.startswith('#'):yield {args.protein_column:line.strip()}
    else:
        with args.blast.open() as f:
            fields=csv.DictReader(f,fieldnames=args.fields.split(',') if args.fields else None,delimiter='\t').fieldnames
        if not fields:raise ValueError('Empty BLAST file')
        if args.protein_column not in fields:raise ValueError('Protein column missing; headerless files require --fields')
        def read_rows():
            with args.blast.open() as f:
                yield from csv.DictReader(f,fieldnames=fields if args.fields else None,delimiter='\t')
    if len(set(fields))!=len(fields) or set(fields)&set(EXTRA):raise ValueError('Duplicate or conflicting input columns')
    def validated():
        for row in read_rows():
            if None in row or any(v is None for v in row.values()) or not row[args.protein_column].strip():raise ValueError('Invalid/empty input row')
            yield row
    return fields,validated


def native_id(accession, mode):
    if mode=='native':return accession
    return jgi_native(accession) if '_JGI_' in accession else None


def load_mappings(connection, requested, protein_index):
    if not requested:return []
    table=pa.table({'accession':list(requested),'gene':list(requested.values())})
    connection.register('requested_genes',table)
    path=str(protein_index/'protein_headers/*.parquet')
    return connection.execute('SELECT DISTINCT r.accession,r.gene,p.uvig,p.taxon,p.kind FROM requested_genes r JOIN read_parquet(?) p USING(gene)',[path]).to_arrow_table().to_pylist()


def classify(link, ambiguous, include_candidates):
    if not link.get('name'):return 'nucleotide_not_in_completed_index','',False,'Official protein link has no cached nucleotide record'
    multiple_records=link.get('multiple_records',False)
    candidate=link['kind']=='legacy' or ambiguous or multiple_records
    topology=link.get('topology') or ''
    if topology.lower()=='provirus':kind='proviral_region'
    elif topology=='GVMAG':kind='viral_genome_bin_record'
    elif link.get('original_coordinates')=='whole':kind='full_viral_contig'
    else:kind='viral_catalogue_record'
    if link['taxon']!=link.get('record_taxon'):return 'protein_nucleotide_taxon_mismatch',kind,False,'Taxon in protein header differs from nucleotide header'
    if candidate:
        status='legacy_id_candidate' if link['kind']=='legacy' else 'ambiguous_taxon_candidate' if ambiguous else 'multiple_contig_candidates'
        reason='Protein belongs to a multi-contig UViG/bin; its individual source contig is unresolved' if multiple_records else 'Candidate retained; no single original protein-to-scaffold assignment is asserted'
        return status,kind,include_candidates,reason
    if kind=='proviral_region':return 'proviral_region_original_scaffold_required',kind,True,'IMG/VR contains the viral region; the complete host scaffold requires IMG/M'
    if kind=='full_viral_contig':return 'found_full_viral_contig',kind,True,''
    return 'found_viral_catalogue_record',kind,True,'Catalogue record exported; complete original scaffold status is not established'


def fasta_checks(path, expected):
    found={};name=None;digest=None;length=0
    def finish():
        if name is None:return
        if name not in expected or name in found:raise ValueError('Unexpected/duplicate extracted record: '+name)
        if length!=expected[name]:raise ValueError('Extracted nucleotide length mismatch: '+name)
        found[name]=dict(length=length,sha256=digest.hexdigest())
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                finish();name=line[1:].split()[0];digest=hashlib.sha256();length=0
            else:
                if name is None:raise ValueError('Extracted sequence before header')
                sequence=line.strip().upper();digest.update(sequence.encode());length+=len(sequence)
    finish()
    if set(found)!=set(expected):raise ValueError('Missing nucleotide records after faidx extraction')
    return found


def run(args):
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'.extract.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return _run_locked(args)


def recover_hosts(args, mapping):
    """Reuse official IMG GFF links, with the IMG/VR header's explicit taxon."""
    from scripts.deepclust.providers.img.img_cached_contigs import run as retrieve_img
    with mapping.open() as f:
        reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames
        rows=[r for r in reader if r['imgvr_sequence_kind']=='proviral_region' and r['imgvr_exported']=='1']
    rows.sort(key=lambda r:tuple(r[field] for field in fields))
    path=args.output/'proviral_hits.tsv'
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(rows)
    output=args.output/'host_scaffolds'
    result=retrieve_img(SimpleNamespace(blast=path,accessions=None,protein_column=args.protein_column,
        cache=args.img_cache,output=output,headerless=False,fields=None,project=None,
        project_column='imgvr_taxon',nucleotide_version=None,verify_objects=False,resume=args.resume))
    with (output/'protein_to_contig.tsv').open() as f:
        mapped=list(csv.DictReader(f,delimiter='\t'))
    requested={r[args.protein_column] for r in mapped}
    found={r[args.protein_column] for r in mapped if r['img_status']=='found'}
    bindings={(r[args.protein_column],r['imgvr_taxon'],r['imgvr_original_scaffold']) for r in mapped if r['img_status']=='found'}
    return dict(output=str(output),requested_proteins=len(requested),found_proteins=len(found),
                mapping_scopes_requested=result['requested_proteins'],mapping_scopes_found=result['found_proteins'],
                full_contigs=result['full_contigs'],status=result['status']),bindings


def original_scaffold_coverage(by_protein, host_bindings):
    whole=set();proviral=set()
    for accession,items in by_protein.items():
        for item in items:
            if not item.get('imgvr_exported'):continue
            binding=(accession,item['imgvr_taxon'],item['imgvr_original_scaffold'])
            if item['imgvr_sequence_kind']=='full_viral_contig' and item['imgvr_original_scaffold'] not in ['', 'NA', 'N/A', '-']:whole.add(binding)
            if item['imgvr_sequence_kind']=='proviral_region':proviral.add(binding)
    pending=proviral-whole-host_bindings
    return dict(proviral_proteins_with_full_scaffold_in_VR=len({p for p,_,_ in proviral&whole}),
                original_host_scaffold_pending=len({p for p,_,_ in pending}),
                original_scaffold_bindings_pending=len(pending)),pending


def _run_locked(args):
    def report(stage,**values):
        result=dict(updated=now(),stage=stage,**values);result['release']=args.release
        write_json(args.output/'status.json',result);print(json.dumps(result),flush=True)
    started=time.monotonic()
    while not (args.nucleotide_index/'ready.json').exists():
        if not args.wait_for_index:raise FileNotFoundError('Nucleotide index not yet ready')
        state=args.nucleotide_index/'status.json'
        if state.exists() and json.loads(state.read_text()).get('stage')=='failed':raise RuntimeError('Nucleotide index worker failed; inspect its log')
        if time.monotonic()-started>args.max_wait_hours*3600:raise TimeoutError('Nucleotide index wait expired')
        report('waiting_for_nucleotide_index');time.sleep(args.poll_seconds)
    index=json.loads((args.nucleotide_index/'ready.json').read_text())
    proteins=json.loads((args.protein_index/'protein_index_ready.json').read_text())
    if index['input']['release']!=args.release or proteins['input']['release']!=args.release:raise ValueError('Protein/nucleotide index releases differ')
    for file in index['files'].values():
        if (args.nucleotide_index/file['name']).stat().st_size!=file['bytes']:raise ValueError('Published nucleotide index file changed')
    fields,read_rows=read_input(args)
    input_path=args.accessions or args.blast
    identity=dict(input=str(input_path.resolve()),input_sha256=digest_file(input_path),protein_column=args.protein_column,
                  id_format=args.id_format,fields=fields,input_kind='accessions' if args.accessions else 'blast',headerless=bool(args.fields),release=args.release,include_candidates=args.include_candidates,
                  nucleotide_index=str(args.nucleotide_index.resolve()),protein_index=str(args.protein_index.resolve()),
                  nucleotide_receipt_sha256=digest_file(args.nucleotide_index/'ready.json'),protein_receipt_sha256=digest_file(args.protein_index/'protein_index_ready.json'))
    if getattr(args,'img_cache',None):identity['img_cache']=str(args.img_cache.resolve())
    request=args.output/'request.json'
    if request.exists():
        if not args.resume or json.loads(request.read_text())!=identity:raise FileExistsError('Output request exists; use --resume for the identical input/options')
    write_json(request,identity)
    requested={}
    unique=set();input_count=0
    for row in read_rows():unique.add(row[args.protein_column].strip());input_count+=1
    for accession in unique:
        gene=native_id(accession,args.id_format)
        if gene:requested[accession]=gene
    report('joining_official_protein_index',requested_proteins=len(requested))
    con=duckdb.connect(str(args.nucleotide_index/index['files']['catalogue']['name']),read_only=True)
    try:
        con.execute('SET threads='+str(args.threads));con.execute("SET memory_limit='"+args.memory_limit.replace("'","''")+"'")
        matches=load_mappings(con,requested,args.protein_index)
        by_protein=defaultdict(list);taxa=defaultdict(set)
        for match in matches:taxa[match['accession']].add(match['taxon'])
        if matches:
            con.register('protein_matches',pa.Table.from_pylist(matches))
            links=con.execute('SELECT p.*,r.name,r.length,r.taxon AS record_taxon,a.original_scaffold,a.original_coordinates,a.topology FROM protein_matches p LEFT JOIN records r USING(uvig) LEFT JOIN annotations a USING(uvig)').to_arrow_table().to_pylist()
        else:links=[]
    finally:con.close()
    uvig_records=defaultdict(set)
    for link in links:
        if link['name']:uvig_records[link['uvig']].add(link['name'])
    selected={};resolved=set();candidates=set();proviral=set();missing=set();ambiguous_proteins=set();contig_ambiguous=set()
    for link in links:
        accession=link['accession'];ambiguous=len(taxa[accession])>1
        link['multiple_records']=len(uvig_records[link['uvig']])>1
        status,kind,export,reason=classify(link,ambiguous,args.include_candidates)
        if ambiguous:ambiguous_proteins.add(accession)
        if link['multiple_records']:contig_ambiguous.add(accession)
        if link['kind']=='legacy' or ambiguous or link['multiple_records']:candidates.add(accession)
        if export:
            selected[link['name']]=link['length']
            if kind=='proviral_region':proviral.add(accession)
            if not ambiguous and not link['multiple_records'] and link['kind']!='legacy':resolved.add(accession)
        else:
            if status not in ['legacy_id_candidate','ambiguous_taxon_candidate','multiple_contig_candidates']:missing.add(accession)
        item=dict(imgvr_status=status,imgvr_native_gene=link['gene'],imgvr_uvig=link['uvig'],imgvr_taxon=link['taxon'],
                  imgvr_identifier_class=link['kind'],imgvr_taxon_ambiguous=int(ambiguous),imgvr_contig_ambiguous=int(link['multiple_records']),imgvr_record_id=link['name'] or '',
                  imgvr_original_scaffold=link['original_scaffold'] or '',imgvr_original_coordinates=link['original_coordinates'] or '',
                  imgvr_topology=link['topology'] or '',imgvr_sequence_kind=kind,imgvr_length=link['length'] or '',
                  imgvr_exported=int(export),imgvr_source_file_id=index['input']['source']['file_id'],imgvr_release=args.release,imgvr_reason=reason)
        by_protein[accession].append(item)
    regions=args.output/'requested_records.txt';regions.write_text(''.join(name+'\n' for name in sorted(selected)))
    fasta=args.output/'viral_records.fna';temporary=Path(str(fasta)+'.partial')
    report('extracting_cached_nucleotides',selected_records=len(selected),matched_proteins=len(by_protein))
    if selected:
        result=subprocess.run([str(args.samtools),'faidx','-n',str(args.line_width),'-r',str(regions),'-o',str(temporary),str(args.nucleotide_index/index['files']['bgzf']['name'])],stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
        (args.output/'faidx.log').write_bytes(result.stderr)
        if result.returncode:raise RuntimeError('Nucleotide faidx extraction failed; inspect faidx.log')
    else:temporary.write_text('')
    checks=fasta_checks(temporary,selected)
    mapping=args.output/'protein_to_nucleotide.tsv';mapping_tmp=Path(str(mapping)+'.partial');statuses=Counter();output_rows=0
    with mapping_tmp.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields+EXTRA,delimiter='\t',lineterminator='\n');writer.writeheader()
        for row in read_rows():
            accession=row[args.protein_column].strip()
            records=by_protein.get(accession)
            if not records:
                status='not_IMG_accession' if accession not in requested else 'not_found_completed_IMGVR_protein_release'
                records=[dict(imgvr_status=status,imgvr_native_gene=requested.get(accession,''),imgvr_exported=0,imgvr_release=args.release,imgvr_reason='Exact native-ID lookup only; absence does not exclude viral origin')]
            for item in records:
                values=dict(item)
                if item.get('imgvr_exported'):values['imgvr_sequence_sha256']=checks[item['imgvr_record_id']]['sha256']
                writer.writerow(dict(row,**values));statuses[item['imgvr_status']]+=1;output_rows+=1
    temporary.replace(fasta);mapping_tmp.replace(mapping)
    host_summary=None;host_bindings=set()
    if getattr(args,'img_cache',None) and proviral:
        report('checking_cached_IMG_host_scaffolds',proviral_proteins=len(proviral))
        host_summary,host_bindings=recover_hosts(args,mapping)
    coverage,pending_bindings=original_scaffold_coverage(by_protein,host_bindings)
    with mapping.open() as source,(args.output/'unresolved_original_scaffolds.tsv').open('w') as out:
        reader=csv.DictReader(source,delimiter='\t');writer=csv.DictWriter(out,fieldnames=reader.fieldnames,delimiter='\t',lineterminator='\n');writer.writeheader()
        for row in reader:
            if row['imgvr_sequence_kind']=='proviral_region' and (row[args.protein_column].strip(),row['imgvr_taxon'],row['imgvr_original_scaffold']) in pending_bindings:writer.writerow(row)
    result=dict(completed=now(),release=args.release,input_rows=input_count,mapping_rows=output_rows,input_unique_proteins=len(unique),
                requested_IMG_proteins=len(requested),matched_proteins=len(by_protein),
                exact_native_id_proteins=sum(1 for p in by_protein if all(x['imgvr_identifier_class']!='legacy' for x in by_protein[p])),
                proteins_with_exported_sequences=len({p for p,v in by_protein.items() if any(x['imgvr_exported'] for x in v)}),
                unambiguous_exact_proteins_exported=len(resolved),legacy_candidate_proteins=sum(1 for p,v in by_protein.items() if any(x['imgvr_identifier_class']=='legacy' for x in v)),
                candidate_proteins=len(candidates),
                proteins_with_taxon_ambiguity=len(ambiguous_proteins),proviral_region_proteins=len(proviral),
                proteins_with_contig_ambiguity=len(contig_ambiguous),proteins_with_failed_nucleotide_links=len(missing),
                nucleotide_records=len(checks),nucleotide_bases=sum(x['length'] for x in checks.values()),
                host_scaffolds=host_summary,**coverage,
                statuses=dict(statuses),cache_only=True,request=identity)
    write_json(args.output/'summary.json',result);report('complete',**result)
    print('IMG/VR proteins found: %d / %d IMG proteins; nucleotide records exported: %d; legacy candidates: %d; taxon ambiguities: %d; contig ambiguities: %d' % (len(by_protein),len(requested),len(checks),result['legacy_candidate_proteins'],len(ambiguous_proteins),len(contig_ambiguous)),flush=True)
    if host_summary:print('Complete IMG host scaffolds found: %d / %d proviral proteins; full scaffold records: %d' % (host_summary['found_proteins'],len(proviral),host_summary['full_contigs']),flush=True)
    return result


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__)
    group=p.add_mutually_exclusive_group(required=True);group.add_argument('--blast',type=Path);group.add_argument('--accessions',type=Path)
    for name in ['protein-index','nucleotide-index','output','samtools']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--img-cache',type=Path,help='Optional cache-only IMG/M fallback for complete host scaffolds of exported proviruses')
    for name in ['protein-column','release','memory-limit']:p.add_argument('--'+name,required=True)
    p.add_argument('--id-format',choices=['deepclust','native'],required=True);p.add_argument('--fields',help='Comma-separated columns for a headerless TSV')
    p.add_argument('--threads',type=int,required=True);p.add_argument('--include-candidates',action='store_true');p.add_argument('--resume',action='store_true');p.add_argument('--wait-for-index',action='store_true')
    p.add_argument('--line-width',type=int,default=default_value(__file__,'line_width'))
    for name in ['poll_seconds','max_wait_hours']:p.add_argument('--'+name.replace('_','-'),type=float,default=default_value(__file__,name))
    args=p.parse_args()
    if min(args.threads,args.line_width,args.poll_seconds,args.max_wait_hours)<=0:p.error('Threads, width and waits must be positive')
    def interrupted(*_):raise KeyboardInterrupt('Extraction interrupted')
    for sig in [signal.SIGTERM,signal.SIGINT]:signal.signal(sig,interrupted)
    try:run(args)
    except BaseException as error:
        write_json(args.output/'status.json',dict(updated=now(),stage='failed',error=str(error)));raise


if __name__=='__main__':main()
