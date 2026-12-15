#!/usr/bin/env python3
"""Search a documented SRA run directly from LOGAN and retain matching full contigs."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import time

from scripts.deepclust.providers.logan.run_to_proteins import stream_tblastn
from scripts.deepclust.providers.logan.revalidate_current_contigs import streamed_fasta



FIELDS='qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen sframe qcovhsp qseq sseq'.split()


def stamp():return time.strftime('%Y-%m-%dT%H:%M:%S%z')


def save(path,value):
    temp=Path(str(path)+'.tmp');temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(path)


def sha256(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda:handle.read(8*2**20),b''):digest.update(block)
    return digest.hexdigest()


def fasta_records(path):
    header=None;sequence=[]
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:yield header,''.join(sequence)
                header=line[1:].strip();sequence=[]
            elif line.strip():sequence.append(line.strip())
    if header is not None:yield header,''.join(sequence)


def recover_subjects(url, cfg, lengths, output):
    """Read the source again and publish complete requested subjects on success."""
    wanted = {name.removeprefix('lcl|'): length for name, length in lengths.items()}
    seen = set()
    partial = output.with_suffix(output.suffix + '.partial')
    with partial.open('w') as handle:
        if wanted:
            for header, sequence in streamed_fasta(url, cfg):
                name = header.split()[0].removeprefix('lcl|')
                if name in wanted:
                    if name in seen or len(sequence) != wanted[name]:
                        raise ValueError('Duplicate or incomplete full contig: ' + name)
                    handle.write(f'>{header}\n{sequence}\n')
                    seen.add(name)
    if seen != wanted.keys():
        raise ValueError('Missing full contigs: ' + ', '.join(sorted(wanted.keys() - seen)))
    partial.replace(output)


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
    base = source_setting(__file__, 'LOGAN_CONTIGS_BASE')
    url = f'{base.rstrip("/")}/{accession}/{accession}.contigs.fa.zst'
    identity['source_url'] = url
    cfg = {name: getattr(args, name) for name in ('curl', 'zstd', 'download_timeout', 'retries')}
    if args.output.exists() and any(args.output.iterdir()):
        prior=args.output/'request.json'
        if not args.resume or not prior.exists() or json.loads(prior.read_text())!=identity:raise FileExistsError('Use a fresh output directory, or --resume an identical query')
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'summary.json').unlink(missing_ok=True)
    save(args.output/'request.json',identity)
    query=args.output/'query.faa';query.write_text('>'+row['protein_id']+'\n'+sequence+'\n')
    temporary=args.output/'tblastn.raw.tsv.partial'
    command=[args.tblastn,'-query',str(query),'-subject','-','-evalue',str(args.evalue),'-num_threads',str(args.threads),
             '-seg',args.seg,'-max_target_seqs',str(args.max_target_seqs),'-outfmt','6 '+' '.join(FIELDS),'-out',str(temporary)]
    print(stamp(),'TBLASTN',row['protein_id'],'length',len(sequence),'against',accession,flush=True)
    stage_started=time.perf_counter()
    with (args.output/'tblastn.log').open('w') as log:
        codes = stream_tblastn(url, cfg, command, log, log)
    timings['tblastn_seconds']=time.perf_counter()-stage_started
    stage_started=time.perf_counter()
    temporary.replace(args.output/'tblastn.raw.tsv')
    with (args.output/'tblastn.raw.tsv').open() as handle:hits=list(csv.DictReader(handle,fieldnames=FIELDS,delimiter='\t'))
    hits.sort(key=lambda h:(-float(h['bitscore']),float(h['evalue']),-float(h['qcovhsp'])))
    with (args.output/'hits.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=FIELDS,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(hits)
    subjects=list(dict.fromkeys(hit['sseqid'] for hit in hits));lengths={hit['sseqid']:int(hit['slen']) for hit in hits}
    output=args.output/'matching_full_contigs.fna'
    recover_subjects(url, cfg, lengths, output)
    if subjects:
        ids=args.output/'matching_contig_ids.txt';ids.write_text('\n'.join(subjects)+'\n')
        records = fasta_records(output)
        best_id=subjects[0].removeprefix('lcl|')
        best_header,best_dna=next((h,s) for h,s in records if h.split()[0].removeprefix('lcl|')==best_id)
        with (args.output/'best_contig.fna').open('w') as handle:
            handle.write('>'+best_header+'\n')
            for start in range(0,len(best_dna),80):handle.write(best_dna[start:start+80]+'\n')
    else:
        (args.output/'best_contig.fna').unlink(missing_ok=True)
        (args.output/'matching_contig_ids.txt').unlink(missing_ok=True)
    best=hits[0] if hits else None
    timings['contig_extraction_and_reporting_seconds']=time.perf_counter()-stage_started
    timings['total_seconds']=time.perf_counter()-total_started
    result=dict(updated=stamp(),protein_id=row['protein_id'],protein_length=len(sequence),sra_accession=accession,
                database=None,database_reused=False,source_url=url,pipeline_exit_codes=codes,
                matching_contigs=len(subjects),hsps=len(hits),best_hit=best,
                full_length_exact_protein_match=bool(best and best['qseq']==sequence and best['sseq']==sequence),
                match_method='same_SRA_LOGAN_contig_TBLASTN',protein_catalogue=catalogue,
                original_catalogue_contig_id_inferred=False,
                tblastn_version=subprocess.check_output([args.tblastn,'-version'],text=True).strip(),command=command,
                full_contigs=str(output),best_contig=str(args.output/'best_contig.fna') if best else None)
    result['timings_seconds']=timings
    save(args.output/'summary.json',result);print(json.dumps(result,indent=2),flush=True)
    return result


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--proteins-tsv',type=Path,required=True)
    parser.add_argument('--protein-id',required=True)
    parser.add_argument('--sra-accession',help='Explicit documented SRR/ERR/DRR run for proteins without an embedded run accession')
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--resume',action='store_true')
    for name in ('curl', 'zstd', 'tblastn'):
        parser.add_argument('--' + name, default=default_value(__file__, name))
    for name in ('download_timeout', 'retries'):
        parser.add_argument('--' + name.replace('_', '-'), type=int, default=default_value(__file__, name))
    parser.add_argument('--threads',type=int,default=default_value(__file__, 'threads'));parser.add_argument('--evalue',type=float,default=default_value(__file__, 'evalue'))
    parser.add_argument('--seg',choices=['yes','no'],default=default_value(__file__, 'seg'))
    parser.add_argument('--max-target-seqs',type=int,default=default_value(__file__,'max_target_seqs'))
    args=parser.parse_args()
    if args.threads<1:parser.error('threads must be positive')
    for tool in [args.curl,args.zstd,args.tblastn]:
        if not shutil.which(tool):parser.error('Required executable missing: '+tool)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with (args.output.parent/(args.output.name+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);search(args)


if __name__=='__main__':main()
