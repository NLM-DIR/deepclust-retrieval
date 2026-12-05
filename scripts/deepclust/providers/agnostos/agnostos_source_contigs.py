#!/usr/bin/env python3
"""Retrieve complete AGNOSTOS source records using published original-data links."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
from collections import defaultdict
import csv
import codecs
import fcntl
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile
import time
from types import SimpleNamespace
from urllib.parse import urljoin, quote, unquote


from scripts.deepclust.common.nucleotide_common import Client, Runner, fasta_records, now, write_json

TARA = source_setting(__file__, 'TARA')
GTDB = source_setting(__file__, 'GTDB')
GOS = source_setting(__file__, 'GOS')


import tempfile
from urllib.parse import urlparse


def report(cache, **values):
    row = dict(updated=now(), **values)
    write_json(cache/'contig_download_status.json', row)
    print(json.dumps(row), flush=True)


def fetch(cache, url, md5=None, expected_bytes=None, *, nucleotide=False):
    folder=cache/'assets'
    folder.mkdir(exist_ok=True)
    key=hashlib.sha256(url.encode()).hexdigest()
    with (folder/(key+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return fetch_locked(cache,url,md5,expected_bytes,nucleotide=nucleotide)


def fetch_locked(cache, url, md5=None, expected_bytes=None, *, nucleotide=False):
    folder = cache/'assets'
    folder.mkdir(exist_ok=True)
    key = hashlib.sha256(url.encode()).hexdigest()
    target = folder/key
    receipt = folder/(key+'.json')
    transport = target
    if receipt.exists():
        saved = json.loads(receipt.read_text())
        if saved.get('storage_format') == 'bgzf':
            target = Path(str(transport) + '.bgz')
    if target.exists() and receipt.exists():
        stat = target.stat()
        if expected_bytes and saved.get('source_bytes', stat.st_size)!=expected_bytes:
            raise ValueError('Cached assembly size mismatch')
        if saved['bytes']==stat.st_size and saved['mtime_ns']==stat.st_mtime_ns and saved.get('expected_md5')==md5:
            if nucleotide and saved.get('storage_format') != 'bgzf':
                return pack_asset(target, receipt, saved)
            return target
        raise ValueError('Cached assembly fingerprint changed')
    target = transport
    partial = Path(str(target)+'.partial')
    command = ['curl','--fail','--location','--silent','--show-error','--connect-timeout','20',
               '--speed-limit','1024','--speed-time','120','--retry','5','--retry-delay','5',
               '--retry-all-errors','--continue-at','-','--output',str(partial),url]
    process = subprocess.Popen(command)
    last = 0
    while process.poll() is None:
        if time.monotonic()-last>=60:
            report(cache,stage='downloading_assembly',source_url=url,
                   bytes_received=partial.stat().st_size if partial.exists() else 0)
            last=time.monotonic()
        time.sleep(2)
    if process.returncode:
        raise subprocess.CalledProcessError(process.returncode,command)
    if expected_bytes and partial.stat().st_size!=expected_bytes:
        raise ValueError('Source assembly size mismatch')
    digest = hashlib.md5()
    with partial.open('rb') as handle:
        for block in iter(lambda:handle.read(8*2**20),b''):
            digest.update(block)
    if md5 and digest.hexdigest()!=md5:
        raise ValueError('Source assembly MD5 mismatch: '+url)
    partial.replace(target)
    stat=target.stat()
    write_json(receipt,dict(source_url=url,bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,
                           md5=digest.hexdigest(),expected_md5=md5,completed=now()))
    if nucleotide:
        return pack_asset(target, receipt, json.loads(receipt.read_text()))
    return target


def pack_asset(target, receipt, saved):
    from scripts.deepclust.common.fasta_storage import bgzip_file, open_source
    packed = Path(str(target) + '.bgz')
    bgzip_file(target, packed)
    def decoded_hash(path):
        digest = hashlib.sha256()
        with open_source(path) as handle:
            for block in iter(lambda: handle.read(4 * 1024 * 1024), b''):
                digest.update(block)
        return digest.digest()
    if decoded_hash(target) != decoded_hash(packed):
        raise ValueError('BGZF round trip changed source FASTA bytes')
    stat = packed.stat()
    saved.update(source_bytes=saved['bytes'], bytes=stat.st_size, mtime_ns=stat.st_mtime_ns, storage_format='bgzf')
    write_json(receipt, saved)
    target.unlink()
    return packed


def ncbi_contig_aliases(report):
    """Map accession/version to exact submitter names from the assembly report."""
    aliases={}
    for line in report.splitlines():
        if not line or line.startswith('#'):continue
        fields=line.split('\t')
        if len(fields)<9:raise ValueError('Malformed NCBI assembly report')
        for accession in [fields[4],fields[6]]:
            if accession=='na':continue
            if accession in aliases and aliases[accession]!=fields[0]:
                raise ValueError('Conflicting NCBI sequence-name mapping')
            aliases[accession]=fields[0]
    return aliases


def ncbi_isolate_contig_aliases(report):
    """Normalize only the report-declared UBA isolate prefix within its assembly."""
    isolates=re.findall(r'^# Isolate:\s+(UBA\d+)\s*$',report,re.M)
    if len(set(isolates))!=1:return {}
    isolate=isolates[0];names=set(ncbi_contig_aliases(report).values());result={}
    for name in names:
        if re.fullmatch(re.escape(isolate)+r'_contig_\d+',name):
            short=name[len(isolate)+1:]
            if short in names:raise ValueError('Ambiguous isolate-prefix contig alias')
            result[name]=[short]
    return result


def ncbi_asset(client, accession):
    prefix,digits=accession.split('_')
    number=digits.split('.')[0]
    root='https://ftp.ncbi.nlm.nih.gov/genomes/all/'+prefix+'/'+ '/'.join(number[i:i+3] for i in range(0,9,3))+'/'
    links=re.findall(r'href="([^"]+)"',client.text(root))
    exact=[x for x in links if x.startswith(accession+'_') and x.endswith('/')]
    if len(exact)!=1:
        raise ValueError('Cannot resolve exact assembly version: '+accession)
    directory=urljoin(root,exact[0])
    filename=exact[0].rstrip('/')+'_genomic.fna.gz'
    checks=client.text(directory+'md5checksums.txt')
    md5=next((line.split()[0] for line in checks.splitlines() if line.split()[-1].removeprefix('./')==filename),None)
    if not md5:
        raise ValueError('NCBI assembly FASTA checksum unavailable')
    report_url=directory+exact[0].rstrip('/')+'_assembly_report.txt'
    report_text=client.text(report_url)
    return dict(url=directory+filename,format='fasta.gz',md5=md5,
                contig_aliases=ncbi_contig_aliases(report_text),
                contig_name_aliases=ncbi_isolate_contig_aliases(report_text),alias_source_url=report_url)


def choose_source(client, rows, overrides):
    row=rows[0];sample=row['sample_id'];source=row['source'].lower()
    supplied=overrides.get((source,sample))
    if supplied:
        return supplied
    if source=='smags':
        base=source_setting(__file__, 'SMAGS')
        name=sample+'.fa'
        links=[unquote(x) for x in re.findall(r'href="([^"]+)"',client.text(base))]
        if name not in links:
            raise ValueError('Exact SMAGs assembly absent from official contig inventory: '+sample)
        return dict(url=base+quote(name,safe=''),format='fasta')
    if source=='tara':
        name=sample+'.assembly.tsv.gz'
        links=[unquote(x) for x in re.findall(r'href="([^"]+)"',client.text(TARA))]
        if name not in links:
            raise ValueError('No exact Tara sample assembly in published inventory: '+sample)
        checks=client.text(TARA+'TARA243.AssemblyGenePrediction.md5')
        wanted=name.removesuffix('.gz')
        md5=next((line.split()[0] for line in checks.splitlines() if line.split()[-1].rsplit('/',1)[-1]==wanted),None)
        if not md5:
            raise ValueError('Tara assembly checksum missing')
        return dict(url=TARA+quote(name,safe=''),format='tara_tsv.gz',uncompressed_md5=md5)
    if source=='hmp' and re.fullmatch(r'SRS\d+',sample):
        # User requires original identifier-based records, not sequence remapping
        # or an unverified replacement assembly from the same biological sample.
        raise ValueError('Original HMP assembly download access unresolved for '+sample+
                         '; use catalogue/HMP_original_assembly_manifest.tsv to recover the original file')
    if source=='gos':
        # The global original reads are intact. A checked per-sample export had
        # concatenated/truncated headers and no recoverable sequence records.
        # Group all requested GOS reads into one pass through this shared asset.
        return dict(url=GOS+'CAM_PROJ_GOS.read.fa',format='fasta',expected_bytes=21029114037)
    match=re.search(r'GC[AF]_\d+\.\d+',sample)
    if match:
        return ncbi_asset(client,match.group())
    if sample.startswith('UBA') or sample=='UBA_bundle':
        return dict(url=GTDB+'gtdb_uba_mags.tar.gz',format='tar.gz',md5='5dbd7bb4a010e4abec3a009629a99933')
    raise ValueError('Original assembly URL is not yet verified for '+source+':'+sample)


def checked_fasta(handle):
    def bounded_lines():
        while True:
            line=handle.readline(65536)
            if not line:break
            if line.startswith('>') and len(line)==65536 and not line.endswith('\n'):
                raise ValueError('Malformed source FASTA: header exceeds 64 KiB')
            yield line
    for header,sequence in fasta_records(bounded_lines()):
        if not sequence:
            raise ValueError('Malformed source FASTA: empty nucleotide record')
        yield header,sequence


def source_records(path, asset):
    fmt=asset['format']
    if fmt=='tara_tsv.gz':
        digest=hashlib.md5()
        with gzip.open(path,'rb') as handle:
            for line in handle:
                digest.update(line)
                if line.startswith(b'#') or line.startswith(b'ContigID\t') or not line.strip():
                    continue
                fields=line.decode().rstrip('\r\n').split('\t')
                if len(fields)!=2:
                    raise ValueError('Unexpected Tara assembly table columns')
                yield fields[0],fields[1],''
        if digest.hexdigest()!=asset['uncompressed_md5']:
            raise ValueError('Tara uncompressed assembly MD5 mismatch')
    elif fmt in ['fasta','fasta.gz']:
        from scripts.deepclust.common.fasta_storage import open_source
        with open_source(path,'rt') as handle:
            for header,sequence in checked_fasta(handle):
                yield header,sequence,''
    elif fmt in ['tar.gz','tar.bz2','tar']:
        with tarfile.open(path,'r|*') as tar:
            for member in tar:
                if not member.isfile() or not re.search(r'\.(?:fna|fa|fasta|fsa)(?:\.gz)?$',member.name,re.I):
                    continue
                with tar.extractfile(member) as handle:
                    raw=gzip.GzipFile(fileobj=handle) if member.name.endswith('.gz') else handle
                    for header,sequence in checked_fasta(codecs.getreader('utf-8')(raw)):
                        yield header,sequence,member.name
    else:
        raise ValueError('Unsupported complete-record source format: '+fmt)


def extract_records(path, asset, rows):
    aliases=defaultdict(list)
    for row in rows:
        sample,contig=row['sample_id'],row['contig_id']
        names={contig,sample+'_'+contig,sample+'-'+contig}
        for separator in ['_','-']:
            if contig.startswith(sample+separator):names.add(contig[len(sample)+1:])
        if row['source'].lower()=='smags':names={contig}
        for name in names:aliases[name].append(row)
    found={}
    for header,sequence,member in source_records(path,asset):
        source_id=header.split()[0]
        mapped_id=asset.get('contig_aliases',{}).get(source_id,source_id)
        source_names={mapped_id,*asset.get('contig_name_aliases',{}).get(mapped_id,[])}
        matching={row['protein_id']:row for name in source_names for row in aliases.get(name,[])}
        for row in matching.values():
            # Disambiguate short UBA contig names by the genome file in the bundle.
            if len({x['sample_id'] for x in matching.values()})>1 and row['sample_id'] not in Path(member).name:
                continue
            coordinates=re.search(r'_[+-]_(\d+)_(\d+)_orf-',row['original_gene_id'])
            if coordinates and (min(map(int,coordinates.groups()))<1 or max(map(int,coordinates.groups()))>len(sequence)):
                raise ValueError('Gene coordinates exceed source contig: '+row['protein_id'])
            identifier='AGNOSTOS|'+row['sample_id']+'|'+row['contig_id']
            record=dict(nucleotide_id=identifier,header=identifier+' source_contig='+header,
                        sequence=sequence,source_url=asset['url'],source_contig_id=source_id,
                        source_archive_member=member,original_gene_id=row['original_gene_id'],
                        source_alias_id=mapped_id,alias_source_url=asset.get('alias_source_url'),
                        alias_rule='report_declared_UBA_isolate_prefix' if mapped_id not in aliases else 'exact_submitter_name',
                        sample_id=row['sample_id'],metadata_contig_id=row['contig_id'],
                        evidence='SMAGs_v1_exact_GFF_mRNA_ID' if row['source'].lower()=='smags' else 'AGNOSTOS_published_exact_gene_contig_mapping',
                        sequence_kind='full_original_sanger_read' if row['source'].lower()=='gos' else 'full_source_assembly_contig')
            if row['protein_id'] in found and found[row['protein_id']]['sequence']!=sequence:
                raise ValueError('Ambiguous source record: '+row['protein_id'])
            found[row['protein_id']]=record
    return found


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--source-manifest',type=Path,help='Verified TSV: source,sample_id,url,format,md5')
    parser.add_argument('--wait-metadata',action='store_true')
    args=parser.parse_args();args.cache.mkdir(parents=True,exist_ok=True)
    mapping=args.root/'agnostos/bulk_source_mapping.tsv'
    while not (args.root/'agnostos/bulk_source_mapping.complete.json').exists():
        if not args.wait_metadata:raise RuntimeError('Run agnostos_metadata.py first')
        state=args.cache/'metadata_status.json'
        if state.exists() and json.loads(state.read_text()).get('stage')=='error':
            raise RuntimeError('Metadata worker failed; inspect its log')
        report(args.root/'agnostos',stage='waiting_for_metadata')
        time.sleep(60)
    overrides={}
    if args.source_manifest:
        with args.source_manifest.open() as handle:
            for row in csv.DictReader(handle,delimiter='\t'):
                overrides[(row['source'].lower(),row['sample_id'])]={k:v for k,v in row.items() if v}
    client=Client(args.cache)
    with (args.root/'agnostos/worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        runner=Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache),'agnostos')
        runner.seed()
        groups=defaultdict(list)
        with mapping.open() as handle:
            for row in csv.DictReader(handle,delimiter='\t'):
                if row['mapping_status']!='mapped':continue
                status=runner.db.execute('SELECT status FROM tasks WHERE protein=?',(row['protein_id'],)).fetchone()
                if status and status[0]=='downloaded':continue
                runner.db.execute("UPDATE tasks SET status='awaiting_source_contig_download',detail='',records='[]' WHERE protein=?",
                                  (row['protein_id'],))
                key=(row['source'].lower(),row['sample_id'])
                if row['sample_id'].startswith('UBA'):key=('gtdb','UBA_bundle')
                if row['source'].lower()=='gos':key=('gos','GOS_bundle')
                groups[key].append(row)
        runner.db.commit()
        plans=[]
        last_export=0
        # Tara first: the largest subgroup has a verified public assembly inventory.
        order={'tara':0,'gtdb':1,'gos':2,'hmp':3}
        for key,rows in sorted(groups.items(),key=lambda item:(order.get(item[0][0],4),item[0])):
            entry=dict(source=key[0],sample_id=key[1],proteins=len(rows),state='planned')
            try:
                asset=choose_source(client,rows,overrides)
                entry.update(asset)
                report(args.root/'agnostos',stage='retrieving_source',**entry)
                if urlparse(asset['url']).hostname == 'ftp.ncbi.nlm.nih.gov':
                    # Consume the checked NCBI download within this run.
                    with tempfile.TemporaryDirectory(dir=args.root/'agnostos') as work:
                        path = fetch(Path(work),asset['url'],asset.get('md5'),asset.get('expected_bytes'))
                        found = extract_records(path,asset,rows)
                else:
                    path = fetch(args.cache,asset['url'],asset.get('md5'),asset.get('expected_bytes'),
                                 nucleotide=asset['format'] in ('fasta','fasta.gz'))
                    found = extract_records(path,asset,rows)
                if key==('gtdb','UBA_bundle') and len(found)<len(rows):
                    fallback=dict(url=GTDB+'gtdb_uba_mags_arc.tar.gz',format='tar.gz',
                                  md5='92d686ffc5db376f16a53f5672d21d25')
                    other=fetch(args.cache,fallback['url'],fallback['md5'])
                    found.update(extract_records(other,fallback,[row for row in rows if row['protein_id'] not in found]))
                    entry['fallback_url']=fallback['url']
                # Publish records only after the whole gzip/assembly checksum validated.
                for row in rows:
                    protein=row['protein_id']
                    if protein in found:
                        record=runner.store(found[protein])
                        runner.db.execute("UPDATE tasks SET status='downloaded',detail='',records=? WHERE protein=?",
                                          (json.dumps([record]),protein))
                    else:
                        runner.db.execute("UPDATE tasks SET status='source_contig_not_found',detail=?,records='[]' WHERE protein=?",
                                          (asset['url']+' :: '+row['contig_id'],protein))
                runner.db.commit()
                entry.update(state='processed',found=len(found),not_found=len(rows)-len(found))
            except Exception as error:
                runner.db.rollback()
                entry.update(state='unresolved_source',error=repr(error))
                for row in rows:
                    runner.db.execute("UPDATE tasks SET status='needs_verified_source_assembly',detail=?,records='[]' WHERE protein=?",
                                      (repr(error),row['protein_id']))
                runner.db.commit()
            plans.append(entry)
            write_json(args.root/'agnostos/source_download_plan.json',dict(updated=now(),groups=plans,total_groups=len(groups)))
            if time.monotonic()-last_export>=300:
                runner.export();last_export=time.monotonic()
            runner.snapshot()
        runner.export();runner.snapshot(running=False)
        report(args.root/'agnostos',stage='finished_contig_pass',groups=len(groups),
               counts=dict(runner.db.execute('SELECT status,COUNT(*) FROM tasks GROUP BY status')))


if __name__=='__main__':main()
