#!/usr/bin/env python3
"""Extract full IMG contigs from the shared cache by exact protein/gene IDs.

Cache-only and read-only: never downloads, restores, or searches by sequence.
Accepts accession lists or BLAST TSVs and preserves all input BLAST columns.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import time

from scripts.deepclust.providers.img.img_project_cache import ProjectCache, digest_file
from scripts.deepclust.common.nucleotide_common import jgi_native, jgi_project, now, write_json

BLAST_FIELDS = 'qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore'.split()
EXTRA = ['img_status','img_project','img_native_gene','img_nucleotide_version','img_contig_id',
         'img_contig_length','img_contig_sha256','img_fasta_record_id','img_source_object',
         'img_source_file_id','img_source_object_sha256','img_error']


def input_rows(args):
    if args.accessions:
        def rows():
            with args.accessions.open() as handle:
                for line in handle:
                    value=line.strip()
                    if not value or value.startswith('#') or value in ['protein_id','accession']:continue
                    if '\t' in value:raise ValueError('--accessions requires one accession per line; use --blast for TSV')
                    yield {'protein_id':value}
        return ['protein_id'],'protein_id',rows()
    with args.blast.open() as handle:
        first=handle.readline().rstrip('\r\n').split('\t')
    headerless=args.headerless or bool(args.fields)
    fields=args.fields.split(',') if args.fields else BLAST_FIELDS if headerless else first
    if args.protein_column not in fields:
        raise ValueError('Protein column is absent; for standard outfmt 6 use --headerless')
    if len(set(fields))!=len(fields) or set(fields)&set(EXTRA):
        raise ValueError('Duplicate columns or input names conflict with img_ output columns')
    def rows():
        with args.blast.open() as handle:
            reader=csv.DictReader(handle,fieldnames=fields if headerless else None,delimiter='\t')
            for row in reader:
                if None in row or any(value is None for value in row.values()):
                    raise ValueError('BLAST row field count does not match the header/--fields')
                yield row
    return fields,args.protein_column,rows()


def lookup(cache, accession, project=None, version=None):
    native=jgi_native(accession)
    project=project or (jgi_project(accession) if '_' in native and not native.startswith('loc_') else None)
    base=dict(img_native_gene=native,img_project=project or '')
    if not project:
        return [dict(base,img_status='project_required',img_error='Bare gene IDs require --project or --project-column')]
    key=cache.db.execute('SELECT project_key FROM aliases WHERE alias=?',(project,)).fetchone()
    if not key:key=cache.db.execute('SELECT project_key FROM projects WHERE project_key=?',(project,)).fetchone()
    if not key:
        return [dict(base,img_status='project_not_cached')]
    base['img_project']=key[0]
    indexed=cache.db.execute("SELECT 1 FROM indexes WHERE project_key=? AND status='complete'"+
                            (' AND nucleotide_version=?' if version else '')+' LIMIT 1',
                            (key[0],version) if version else (key[0],)).fetchone()
    if not indexed:
        return [dict(base,img_status='project_version_not_indexed')]
    records=cache.retrieve_gene(project,native,version)
    if not records:
        return [dict(base,img_status='gene_not_in_cached_index')]
    return [dict(base,img_status='found',record=record) for record in records]


def run(args):
    input_path=args.accessions or args.blast
    fields,protein_column,rows=input_rows(args)
    fingerprint=digest_file(input_path)
    identity=dict(input=str(input_path.resolve()),input_sha256=fingerprint,
                  cache=str(args.cache.resolve()),protein_column=protein_column,
                  project=args.project,project_column=args.project_column,nucleotide_version=args.nucleotide_version,
                  fields=fields,verify_objects=args.verify_objects)
    if args.output.exists() and any(args.output.iterdir()):
        manifest=args.output/'request.json'
        if not args.resume or not manifest.exists() or json.loads(manifest.read_text())!=identity:
            raise FileExistsError('Output exists; use --resume only for the identical input and lookup options')
    args.output.mkdir(parents=True,exist_ok=True)
    write_json(args.output/'request.json',identity)
    cache=ProjectCache(args.cache,readonly=True)
    memo={};written={};verified=set();counts=Counter();missing=Counter();unique_proteins=set();found_proteins=set()
    fasta_path=args.output/'full_contigs.fna';mapping_path=args.output/'protein_to_contig.tsv'
    last=time.monotonic();input_count=0;output_count=0
    try:
        with Path(str(fasta_path)+'.partial').open('w') as fasta,Path(str(mapping_path)+'.partial').open('w') as output:
            writer=csv.DictWriter(output,fieldnames=fields+EXTRA,delimiter='\t',lineterminator='\n')
            writer.writeheader()
            for original in rows:
                input_count+=1;protein=original[protein_column].strip()
                if not protein:raise ValueError('Empty protein accession at input row '+str(input_count))
                project=original.get(args.project_column) if args.project_column else args.project
                memo_key=(protein,project,args.nucleotide_version);unique_proteins.add(memo_key)
                if memo_key not in memo:
                    result=lookup(cache,protein,project,args.nucleotide_version)
                    packed=[]
                    for item in result:
                        record=item.pop('record',None)
                        if record:
                            path=record['cache_object']
                            if args.verify_objects and path not in verified:
                                if digest_file(path)!=record['source_object_sha256']:
                                    raise ValueError('Cached object SHA256 mismatch: '+path)
                                verified.add(path)
                            sequence=record['sequence'];sha256=hashlib.sha256(sequence.upper().encode()).hexdigest()
                            key=(record['project'],record['nucleotide_version'],record['nucleotide_id'])
                            identifier='|'.join(key)
                            if key in written and written[key]!=sha256:
                                raise ValueError('Conflicting cached sequence for '+identifier)
                            if key not in written:
                                fasta.write('>'+identifier+' original_header='+record['header']+'\n')
                                for offset in range(0,len(sequence),80):fasta.write(sequence[offset:offset+80]+'\n')
                                written[key]=sha256
                            item.update(img_nucleotide_version=record['nucleotide_version'],img_contig_id=record['nucleotide_id'],
                                        img_contig_length=len(sequence),img_contig_sha256=sha256,img_fasta_record_id=identifier,
                                        img_source_object=path,img_source_file_id=record['source_file_id'],
                                        img_source_object_sha256=record['source_object_sha256'])
                        packed.append(item)
                    memo[memo_key]=packed
                    status=packed[0]['img_status'];counts[status]+=1
                    if status=='found':found_proteins.add(memo_key)
                    else:missing[(packed[0]['img_project'],status)]+=1
                for item in memo[memo_key]:
                    writer.writerow(dict(original,**item));output_count+=1
                if time.monotonic()-last>=60:
                    print(now(),'input rows',input_count,'proteins found',len(found_proteins),'/',len(unique_proteins),flush=True)
                    last=time.monotonic()
        Path(str(fasta_path)+'.partial').replace(fasta_path)
        Path(str(mapping_path)+'.partial').replace(mapping_path)
        with (args.output/'missing_projects.tsv').open('w') as handle:
            writer=csv.writer(handle,delimiter='\t',lineterminator='\n');writer.writerow(['project','status','proteins'])
            for (project,status),number in sorted(missing.items()):writer.writerow([project,status,number])
        result=dict(updated=now(),status='complete' if len(found_proteins)==len(unique_proteins) else 'finished_with_unresolved',
                    input_rows=input_count,mapping_rows=output_count,requested_proteins=len(unique_proteins),
                    found_proteins=len(found_proteins),not_found_proteins=len(unique_proteins)-len(found_proteins),
                    full_contigs=len(written),counts=dict(counts),cache_only=True,**identity)
        write_json(args.output/'summary.json',result)
        print(json.dumps(result,indent=2),flush=True)
        print('IMG proteins found in cache: %d / %d; full contigs: %d' %
              (len(found_proteins),len(unique_proteins),len(written)),flush=True)
        return result
    finally:cache.db.close()


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--accessions',type=Path,help='One IMG/native/DeepClust protein accession per line')
    group.add_argument('--blast',type=Path,help='Headered BLAST TSV, or standard outfmt 6 with --headerless')
    parser.add_argument('--protein-column',default=default_value(__file__, 'protein_column'))
    parser.add_argument('--headerless',action='store_true')
    parser.add_argument('--fields',help='Comma-separated fields for custom headerless outfmt 6')
    parser.add_argument('--project',help='GOLD ID, IMG taxon ID, or canonical project key for bare gene IDs')
    parser.add_argument('--project-column',help='Per-row project column in --blast')
    parser.add_argument('--nucleotide-version',help='Pin an immutable cached nucleotide-file version key')
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--resume',action='store_true',help='Re-export the same request after additional cache files become available')
    parser.add_argument('--verify-objects',action='store_true',help='Rehash each entire FASTA object once before extraction')
    args=parser.parse_args()
    if args.project and args.project_column:parser.error('Choose --project or --project-column')
    if args.project_column and not args.blast:parser.error('--project-column requires --blast')
    run(args)


if __name__=='__main__':main()
