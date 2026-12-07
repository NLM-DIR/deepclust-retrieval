#!/usr/bin/env python3
"""Test one protein against a documented SRA run's LOGAN nucleotide database.

Retain only the BLAST database and provenance in the shared cache. Downloaded
zstd data are temporary; no decompressed assembly FASTA is written to disk.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

import requests



FIELDS='qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen sframe qcovhsp qseq sseq'.split()


def stamp():return time.strftime('%Y-%m-%dT%H:%M:%S%z')


def save(path,value):
    temp=Path(str(path)+'.tmp');temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(path)


def sha256(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda:handle.read(8*2**20),b''):digest.update(block)
    return digest.hexdigest()


def execute(command,**kwargs):
    subprocess.run([str(x) for x in command],check=True,**kwargs)


def fasta_records(path):
    header=None;sequence=[]
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:yield header,''.join(sequence)
                header=line[1:].strip();sequence=[]
            elif line.strip():sequence.append(line.strip())
    if header is not None:yield header,''.join(sequence)


def prepare_database(args,accession,timings,*,contigs_base=None):
    stage_started=time.perf_counter()
    root=args.cache/accession;root.mkdir(parents=True,exist_ok=True)
    prefix=root/'db/contigs';receipt=root/'database.json'
    if contigs_base is None:
        contigs_base=source_setting(__file__,'LOGAN_CONTIGS_BASE')
    url=f'{contigs_base.rstrip("/")}/{accession}/{accession}.contigs.fa.zst'
    with (root/'database.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if receipt.exists():
            info=json.loads(receipt.read_text())
            if info['sra_accession']!=accession:raise ValueError('Cached database belongs to another SRA run')
            if info['source_url']!=url:raise ValueError('Cached database source differs; use a separate cache for a different source')
            for item in info['database_files']:
                path=root/'db'/item['name']
                if not path.exists() or path.stat().st_size!=item['bytes']:raise ValueError('Cached BLAST database missing or changed')
                if args.verify_cache and sha256(path)!=item['sha256']:raise ValueError('Cached BLAST database checksum changed')
            execute(['blastdbcmd','-db',prefix,'-info'],stdout=subprocess.DEVNULL)
            timings['cache_validation_seconds']=time.perf_counter()-stage_started
            print(stamp(),'REUSE cached BLAST database',prefix,flush=True)
            return prefix,info,True
        compressed=root/(accession+'.contigs.fa.zst.partial')
        if args.existing_contigs:
            source=args.existing_contigs.resolve()
            if not source.is_file():raise FileNotFoundError(source)
            info=dict(sra_accession=accession,source_url=url,adopted_local_file=str(source))
        else:
            source=compressed
            with requests.head(url,timeout=(15,30),allow_redirects=True) as response:
                response.raise_for_status()
                expected=int(response.headers['Content-Length'])
                identity=dict(sra_accession=accession,source_url=url,bytes=expected,
                              etag=response.headers.get('ETag'),last_modified=response.headers.get('Last-Modified'))
            download_receipt=root/'download.json'
            if download_receipt.exists() and json.loads(download_receipt.read_text())!=identity:
                raise ValueError('LOGAN source version changed; refusing to resume mixed bytes')
            save(download_receipt,identity)
            if source.exists() and source.stat().st_size>expected:raise ValueError('Partial LOGAN download exceeds expected size')
            if not source.exists() or source.stat().st_size!=expected:
                print(stamp(),'DOWNLOAD one LOGAN run',accession,'bytes',expected,flush=True)
                execute(['curl','--fail','--location','--silent','--show-error','--connect-timeout','15',
                         '--retry','5','--retry-delay','5','--retry-all-errors','--continue-at','-',
                         '--output',source,url])
            else:
                print(stamp(),'REUSE complete downloaded LOGAN input for interrupted database build',accession,flush=True)
            if source.stat().st_size!=expected:raise ValueError('LOGAN compressed file size differs from source')
            info=identity
        timings['download_or_adoption_seconds']=time.perf_counter()-stage_started
        stage_started=time.perf_counter()
        info.update(compressed_sha256=sha256(source),compressed_bytes=source.stat().st_size)
        timings['source_hash_seconds']=time.perf_counter()-stage_started
        build=root/'db.building'
        if build.exists():shutil.rmtree(build)
        build.mkdir()
        command=['makeblastdb','-in','-','-dbtype','nucl','-parse_seqids','-title',f'LOGAN {accession} contigs','-out',str(build/'contigs')]
        print(stamp(),'BUILD nucleotide BLAST database by streaming decompression',flush=True)
        stage_started=time.perf_counter()
        with (root/'makeblastdb.log').open('ab') as log:
            decoder=subprocess.Popen(['zstd','-d','-c',str(source)],stdout=subprocess.PIPE,stderr=log)
            builder=subprocess.Popen(command,stdin=decoder.stdout,stdout=log,stderr=subprocess.STDOUT)
            decoder.stdout.close()
            build_code=builder.wait()
            decode_code=decoder.wait()
            if build_code or decode_code:raise RuntimeError(f'BLAST database build/decompression failed: {build_code}/{decode_code}')
        timings['database_build_seconds']=time.perf_counter()-stage_started
        stage_started=time.perf_counter()
        validation_log=root/'blastdbcheck.log'
        try:
            with validation_log.open('w') as log:
                execute(['blastdbcheck','-db',build/'contigs','-dbtype','nucl','-full'],stdout=log,stderr=subprocess.STDOUT)
        except subprocess.CalledProcessError as error:
            # Fixture directories may disappear during exception unwinding. Keep
            # the validator's explanation in the exception as well as on disk.
            with validation_log.open('rb') as log:
                log.seek(0,os.SEEK_END)
                log.seek(max(0,log.tell()-8192))
                detail=log.read().decode('utf-8',errors='replace').strip()
            raise RuntimeError('BLAST database validation failed (exit %s); %s\n%s' %
                               (error.returncode,validation_log,detail)) from error
        database_info=subprocess.check_output(['blastdbcmd','-db',build/'contigs','-info'],text=True)
        if not re.search(r'[1-9][0-9,]* sequences',database_info):raise ValueError('Built BLAST database contains no sequences')
        info.update(created=stamp(),database_info=database_info,
                    makeblastdb_version=subprocess.check_output(['makeblastdb','-version'],text=True).strip(),
                    database_files=[dict(name=p.name,bytes=p.stat().st_size,sha256=sha256(p)) for p in sorted(build.iterdir())])
        if (root/'db').exists():raise FileExistsError('Unregistered BLAST database already exists')
        build.replace(root/'db');save(receipt,info)
        # Only delete temporary bytes owned by this cache, after DB validation.
        if source==compressed:source.unlink()
        timings['database_validation_and_publication_seconds']=time.perf_counter()-stage_started
        print(stamp(),'VALIDATED BLAST database; no decompressed FASTA or temporary downloaded zstd retained',flush=True)
        return prefix,info,False


def select_protein(path,protein_id,sra_accession=None):
    if sra_accession is not None and not re.fullmatch(r'[SED]RR\d+',sra_accession):
        raise ValueError('Explicit SRA accession must be an SRR, ERR or DRR run')
    if not protein_id:raise ValueError('protein_id must be supplied explicitly')
    with path.open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            if row['protein_id']==protein_id:
                match=re.fullmatch(r'(?P<catalogue>MERC|SRC)_(?P<run>[SED]RR\d+)_\d+',row['protein_id'])
                if not match and sra_accession is None:raise ValueError('Supply --sra-accession for a protein without an encoded MERC/SRC run')
                if match and sra_accession is not None and match['run']!=sra_accession:
                    raise ValueError('Explicit SRA run conflicts with protein accession')
                sequence=row['sequence'].upper().rstrip('*')
                if not sequence or not re.fullmatch('[ABCDEFGHIKLMNPQRSTVWXYZUO]+',sequence):raise ValueError('Invalid protein sequence')
                return row,sra_accession or match['run'],sequence
    raise ValueError('Requested protein accession not found')


def search(args):
    total_started=time.perf_counter();timings={}
    row,accession,sequence=select_protein(args.proteins_tsv,args.protein_id,getattr(args,'sra_accession',None))
    catalogue=row['protein_id'].split('_',1)[0]
    identity=dict(protein_id=row['protein_id'],protein_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                  sra_accession=accession,evalue=args.evalue,seg=args.seg,max_target_seqs=args.max_target_seqs)
    if args.output.exists() and any(args.output.iterdir()):
        prior=args.output/'request.json'
        if not args.resume or not prior.exists() or json.loads(prior.read_text())!=identity:raise FileExistsError('Use a fresh output directory, or --resume an identical query')
    args.output.mkdir(parents=True,exist_ok=True);save(args.output/'request.json',identity)
    query=args.output/'query.faa';query.write_text('>'+row['protein_id']+'\n'+sequence+'\n')
    prefix,source,reused=prepare_database(args,accession,timings)
    temporary=args.output/'tblastn.raw.tsv.partial'
    command=['tblastn','-query',str(query),'-db',str(prefix),'-evalue',str(args.evalue),'-num_threads',str(args.threads),
             '-seg',args.seg,'-max_target_seqs',str(args.max_target_seqs),'-outfmt','6 '+' '.join(FIELDS),'-out',str(temporary)]
    print(stamp(),'TBLASTN',row['protein_id'],'length',len(sequence),'against',accession,flush=True)
    stage_started=time.perf_counter()
    with (args.output/'tblastn.log').open('w') as log:execute(command,stdout=log,stderr=subprocess.STDOUT)
    timings['tblastn_seconds']=time.perf_counter()-stage_started
    stage_started=time.perf_counter()
    temporary.replace(args.output/'tblastn.raw.tsv')
    with (args.output/'tblastn.raw.tsv').open() as handle:hits=list(csv.DictReader(handle,fieldnames=FIELDS,delimiter='\t'))
    hits.sort(key=lambda h:(-float(h['bitscore']),float(h['evalue']),-float(h['qcovhsp'])))
    with (args.output/'hits.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=FIELDS,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(hits)
    subjects=list(dict.fromkeys(hit['sseqid'] for hit in hits));lengths={hit['sseqid']:int(hit['slen']) for hit in hits}
    output=args.output/'matching_full_contigs.fna'
    if subjects:
        ids=args.output/'matching_contig_ids.txt';ids.write_text('\n'.join(subjects)+'\n')
        execute(['blastdbcmd','-db',prefix,'-entry_batch',ids,'-outfmt','%f','-out',output])
        records=list(fasta_records(output));seen=set()
        for header,dna in records:
            identifier=header.split()[0].removeprefix('lcl|')
            expected=next((s for s in subjects if s.removeprefix('lcl|')==identifier),None)
            if expected is None or len(dna)!=lengths[expected]:raise ValueError('blastdbcmd did not return the expected complete contig')
            seen.add(expected)
        if seen!=set(subjects):raise ValueError('Missing full contig after BLAST database extraction')
        best_id=subjects[0].removeprefix('lcl|')
        best_header,best_dna=next((h,s) for h,s in records if h.split()[0].removeprefix('lcl|')==best_id)
        with (args.output/'best_contig.fna').open('w') as handle:
            handle.write('>'+best_header+'\n')
            for start in range(0,len(best_dna),80):handle.write(best_dna[start:start+80]+'\n')
    else:output.write_text('')
    best=hits[0] if hits else None
    timings['contig_extraction_and_reporting_seconds']=time.perf_counter()-stage_started
    timings['total_seconds']=time.perf_counter()-total_started
    result=dict(updated=stamp(),protein_id=row['protein_id'],protein_length=len(sequence),sra_accession=accession,
                database=str(prefix),database_reused=reused,source_url=source['source_url'],
                source_compressed_sha256=source['compressed_sha256'],matching_contigs=len(subjects),hsps=len(hits),best_hit=best,
                full_length_exact_protein_match=bool(best and best['qseq']==sequence and best['sseq']==sequence),
                match_method='same_SRA_LOGAN_contig_TBLASTN',protein_catalogue=catalogue,
                original_catalogue_contig_id_inferred=False,
                tblastn_version=subprocess.check_output(['tblastn','-version'],text=True).strip(),command=command,
                full_contigs=str(output),best_contig=str(args.output/'best_contig.fna') if best else None)
    result['timings_seconds']=timings
    save(args.output/'summary.json',result);print(json.dumps(result,indent=2),flush=True)
    return result


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--proteins-tsv',type=Path,required=True)
    parser.add_argument('--protein-id',required=True)
    parser.add_argument('--sra-accession',help='Explicit documented SRR/ERR/DRR run for proteins without an embedded run accession')
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--existing-contigs',type=Path,help='Reuse an existing same-run LOGAN zstd file; never delete this external file')
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--resume',action='store_true')
    parser.add_argument('--verify-cache',action='store_true',help='Rehash all cached BLAST database files before reuse')
    parser.add_argument('--threads',type=int,default=default_value(__file__, 'threads'));parser.add_argument('--evalue',type=float,default=default_value(__file__, 'evalue'))
    parser.add_argument('--seg',choices=['yes','no'],default=default_value(__file__, 'seg'))
    parser.add_argument('--max-target-seqs',type=int,default=default_value(__file__,'max_target_seqs'))
    args=parser.parse_args()
    if args.threads<1:parser.error('threads must be positive')
    for tool in ['curl','zstd','makeblastdb','blastdbcheck','blastdbcmd','tblastn']:
        if not shutil.which(tool):parser.error('Required executable missing: '+tool)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with (args.output.parent/(args.output.name+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);search(args)


if __name__=='__main__':main()
