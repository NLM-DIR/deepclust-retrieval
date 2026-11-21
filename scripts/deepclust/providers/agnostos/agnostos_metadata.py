#!/usr/bin/env python3
"""Cache the published AGNOSTOS original-data tables and map requested proteins."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
from contextlib import nullcontext
import fcntl
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile
import time

from scripts.deepclust.common.nucleotide_common import now, write_json


URL = source_setting(__file__, 'URL')
SIZE = source_setting(__file__, 'SIZE')
MD5 = source_setting(__file__, 'MD5')
NAME = source_setting(__file__, 'NAME')


def report(cache, **values):
    result = dict(updated=now(), **values)
    write_json(cache / 'metadata_status.json', result)
    print(json.dumps(result), flush=True)


def acquire(cache):
    final = cache / NAME
    partial = Path(str(final) + '.partial')
    receipt = cache / 'metadata_download.complete.json'
    if final.exists() and receipt.exists():
        saved = json.loads(receipt.read_text())
        stat = final.stat()
        if saved.get('bytes') == stat.st_size == SIZE and saved.get('mtime_ns') == stat.st_mtime_ns and saved.get('md5') == MD5:
            return final
        raise ValueError('Cached AGNOSTOS metadata fingerprint changed')
    if not final.exists():
        command = ['curl', '--fail', '--location', '--silent', '--show-error', '--continue-at', '-',
                   '--retry', '5', '--retry-delay', '5', '--retry-all-errors', '--output', str(partial), URL]
        proc = subprocess.Popen(command)
        last = 0
        while proc.poll() is None:
            if time.monotonic() - last >= 60:
                size = partial.stat().st_size if partial.exists() else 0
                report(cache, stage='downloading', bytes_received=size, source_bytes=SIZE, percent=size/SIZE*100)
                last = time.monotonic()
            time.sleep(2)
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, command)
        if partial.stat().st_size != SIZE:
            raise ValueError('AGNOSTOS metadata size mismatch')
    target = final if final.exists() else partial
    report(cache, stage='verifying_md5', source_bytes=SIZE)
    digest = hashlib.md5()
    with target.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 2**20), b''):
            digest.update(block)
    if target.stat().st_size != SIZE or digest.hexdigest() != MD5:
        raise ValueError('AGNOSTOS metadata checksum mismatch; source retained for inspection')
    if target == partial:
        partial.replace(final)
    write_json(receipt, dict(source_url=URL, bytes=SIZE, md5=MD5, mtime_ns=final.stat().st_mtime_ns, completed=now()))
    return final


def map_archive(cache, archive, proteins_path, initial=None, mapping_errors=None):
    variants = {}
    requested = set()
    with proteins_path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            protein = row['protein_id']
            requested.add(protein)
            native = protein.removeprefix('AGNOSTOS_')
            variants[native.encode()] = protein
            prefix, sep, rest = native.partition('_')
            if prefix.lower() in ['hmp', 'tara', 'osd', 'gos', 'malaspina']:
                for origin in {prefix, prefix.lower(), prefix.upper()}:
                    variants[(origin + '|' + rest).encode()] = protein
            variants[('GTDB|' + native).encode()] = protein
    found = dict(initial or {})
    tables = []
    started = time.monotonic()
    last = 0
    with tarfile.open(archive, 'r|gz') if archive else nullcontext([]) as tar:
        for member in tar:
            if not member.isfile() or not member.name.endswith('.tsv.gz'):
                continue
            tables.append(member.name)
            report(cache, stage='mapping', table=member.name, found=len(found), requested=len(requested))
            with tar.extractfile(member) as source, gzip.GzipFile(fileobj=source) as table:
                for line in table:
                    gene = line.rstrip(b'\r\n').rpartition(b'\t')[2]
                    protein = variants.get(gene)
                    if protein:
                        fields = line.decode().rstrip('\r\n').split('\t')
                        if len(fields) not in [3, 4]:
                            raise ValueError('Unexpected original-data table columns')
                        record = dict(protein_id=protein, source=fields[0] if len(fields)==4 else 'GTDB',
                                      sample_id=fields[-3], contig_id=fields[-2], original_gene_id=fields[-1],
                                      archive_member=member.name)
                        prior = found.get(protein)
                        if prior and prior != record:
                            raise ValueError('Conflicting original-data mapping: ' + protein)
                        found[protein] = record
                    if time.monotonic() - last >= 60:
                        report(cache, stage='mapping', table=member.name, found=len(found), requested=len(requested),
                               elapsed_seconds=time.monotonic()-started)
                        last = time.monotonic()
    destination = proteins_path.parent / 'bulk_source_mapping.tsv'
    columns = ['protein_id','mapping_status','source','sample_id','contig_id','original_gene_id','archive_member','mapping_reason']
    with Path(str(destination)+'.partial').open('w') as out:
        writer = csv.DictWriter(out, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for protein in sorted(requested):
            writer.writerow(dict(found.get(protein, dict(protein_id=protein)),
                                 mapping_status='mapped' if protein in found else 'not_found_in_metadata',
                                 mapping_reason=(mapping_errors or {}).get(protein,'')))
    Path(str(destination)+'.partial').replace(destination)
    # Preserve every original hit field and its complete protein sequence.
    hits = proteins_path.parent / 'hits.tsv'
    if hits.exists():
        output = proteins_path.parent / 'hits_with_source_mapping.tsv'
        with hits.open() as inp, Path(str(output)+'.partial').open('w') as out:
            reader = csv.DictReader(inp, delimiter='\t')
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            extra = ['mapping_status','source','sample_id','contig_id','original_gene_id','archive_member']
            writer.writerow(reader.fieldnames+['agnostos_'+x for x in extra])
            for hit in reader:
                record = found.get(hit['member_id'], {})
                writer.writerow([hit[x] for x in reader.fieldnames] +
                                ['mapped' if record else 'not_found_in_metadata'] + [record.get(x,'') for x in extra[1:]])
        Path(str(output)+'.partial').replace(output)
    receipt = dict(requested=len(requested), found=len(found), not_found=len(requested)-len(found),
                   tables=tables, source_url=URL if archive else None, archive_md5=MD5 if archive else None,
                   additional_sources=sorted({r['archive_member'] for r in (initial or {}).values()}), completed=now())
    write_json(proteins_path.parent/'bulk_source_mapping.complete.json', receipt)
    report(cache, stage='mapping_complete', **receipt)
    print('AGNOSTOS proteins found in metadata: %d / %d' % (len(found),len(requested)), flush=True)
    return found


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--local-archive', type=Path)
    parser.add_argument('--smags-index', type=Path, help='Completed original SMAGs GFF index')
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with (args.cache/'metadata.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            proteins_path = args.root/'agnostos/proteins.tsv'
            initial = {}
            mapping_errors = {}
            only_smags = False
            if args.smags_index:
                from scripts.deepclust.providers.agnostos.smags_metadata import lookup, native_id
                with proteins_path.open() as handle:
                    proteins = [r['protein_id'] for r in csv.DictReader(handle, delimiter='\t')]
                only_smags = bool(proteins) and all(native_id(p) for p in proteins)
                for protein, rows in lookup(proteins, args.smags_index).items():
                    if len(rows) > 1:
                        mapping_errors[protein]='multiple_SMAGs_contigs_require_occurrence_aware_full_export'
                        continue
                    if rows:
                        r = rows[0]
                        initial[protein] = dict(protein_id=protein, source='smags', sample_id=r['assembly'],
                            contig_id=r['contig_id'], original_gene_id=r['gene_id'], archive_member=r['source_url'])
            archive = None if only_smags else (args.local_archive or acquire(args.cache))
            map_archive(args.cache, archive, proteins_path, initial, mapping_errors)
        except Exception as error:
            report(args.cache, stage='error', error=repr(error))
            raise


if __name__ == '__main__':
    main()
