#!/usr/bin/env python3
"""Run an explicitly configured protein batch against a cached source assembly.

Stream a local bzip2 assembly into BLAST; preserve only database/provenance in
the cache. Hits are similarity candidates, never official parent assignments.
"""

import argparse
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time


FIELDS = 'qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen sframe qcovhsp'.split()


def digest(path, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def run(config):
    start = time.monotonic(); timings = {}
    cache = Path(config['database_cache']); cache.mkdir(parents=True, exist_ok=True)
    output = Path(config['output']); output.mkdir(parents=True, exist_ok=True)
    source = Path(config['source_bzip2'])
    identity = {key: config[key] for key in ('source_url', 'source_md5', 'source_bytes')}
    prefix = cache / 'db' / 'contigs'
    tools = config['executables']
    def execute(command, **kwargs):
        return subprocess.run([str(x) for x in command], check=True, **kwargs)
    with (cache / 'database.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        receipt = cache / 'database.json'
        if receipt.exists():
            info = json.loads(receipt.read_text())
            if info['source'] != identity:
                raise ValueError('Cached assembly source differs')
            for item in info['database_files']:
                p = cache / 'db' / item['name']
                if p.stat().st_size != item['bytes'] or digest(p) != item['sha256']:
                    raise ValueError('Cached database changed')
        else:
            t = time.monotonic()
            if source.stat().st_size != config['source_bytes'] or digest(source, 'md5') != config['source_md5']:
                raise ValueError('Source size or publisher checksum differs')
            build = cache / 'db.building'; build.mkdir()
            command = [tools['makeblastdb'], '-in', '-', '-dbtype', 'nucl', '-parse_seqids',
                       '-title', config['assembly_label'], '-out', build / 'contigs']
            with (cache / 'build.log').open('wb') as log:
                decoder = subprocess.Popen([tools['bzip2'], '-dc', str(source)], stdout=subprocess.PIPE, stderr=log)
                builder = subprocess.Popen([str(x) for x in command], stdin=decoder.stdout, stdout=log, stderr=log)
                decoder.stdout.close()
                build_code = builder.wait(); decode_code = decoder.wait()
                if build_code or decode_code:
                    raise RuntimeError(f'Build/decode failed: {build_code}/{decode_code}')
            try:
                with (cache / 'validation.log').open('w') as log:
                    execute([tools['blastdbcheck'], '-db', build / 'contigs', '-dbtype', 'nucl', '-full'], stdout=log, stderr=subprocess.STDOUT)
            except subprocess.CalledProcessError as error:
                detail = (cache / 'validation.log').read_text(errors='replace')[-8192:]
                raise RuntimeError('BLAST database validation failed: ' + detail) from error
            dbinfo = subprocess.check_output([tools['blastdbcmd'], '-db', str(build / 'contigs'), '-info'], text=True)
            info = dict(source=identity, database_info=dbinfo,
                        source_sha256=digest(source), database_files=[dict(name=p.name, bytes=p.stat().st_size,
                        sha256=digest(p)) for p in sorted(build.iterdir())])
            build.replace(cache / 'db'); save(receipt, info)
            timings['database_build_and_validation_seconds'] = time.monotonic() - t
        # Explicitly authorized deletion applies only to this named input, after
        # validated publication. No decompressed assembly is ever written.
        if config['remove_source_after_validation'] and source.exists():
            if digest(source, 'md5') != config['source_md5']:
                raise ValueError('Refusing removal of changed source')
            source.unlink()
    save(output / 'request.json', config)
    with Path(config['proteins_tsv']).open() as handle:
        rows = [row for row in csv.DictReader(handle, delimiter='\t') if row['protein_id'] in config['protein_ids']]
    if {row['protein_id'] for row in rows} != set(config['protein_ids']):
        raise ValueError('Some requested proteins missing')
    with (output / 'proteins.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t'); writer.writeheader(); writer.writerows(rows)
    queries = output / 'queries.faa'
    with queries.open('w') as handle:
        for index, row in enumerate(rows):
            seq = row['sequence'].upper()
            if config['remove_one_terminal_stop'] and seq.endswith('*'):
                seq = seq[:-1]
            handle.write(f'>q{index}\n{seq}\n')
    raw = output / 'alignments.raw.tsv'
    command = [tools['tblastn'], '-query', queries, '-db', prefix, '-out', raw,
               '-outfmt', '6 ' + ' '.join(FIELDS)]
    for key, value in config['tblastn_parameters'].items():
        command.extend(['-' + key, str(value)])
    t = time.monotonic(); execute(command); timings['tblastn_seconds'] = time.monotonic() - t
    subjects = set(); found = set(); alignments = []
    with raw.open() as handle:
        for values in csv.reader(handle, delimiter='\t'):
            hit = dict(zip(FIELDS, values)); row = rows[int(hit['qseqid'][1:])]
            hit['protein_id'] = row['protein_id']; hit['query_sequence'] = row['sequence']
            hit['mapping_status'] = 'similarity_candidate'
            subjects.add(hit['sseqid']); found.add(hit['protein_id']); alignments.append(hit)
    with (output / 'alignments.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=['protein_id', 'query_sequence', 'mapping_status'] + FIELDS, delimiter='\t')
        writer.writeheader(); writer.writerows(alignments)
    if subjects:
        entries = output / 'matching_subjects.txt'; entries.write_text('\n'.join(sorted(subjects)) + '\n')
        execute([tools['blastdbcmd'], '-db', prefix, '-entry_batch', entries, '-outfmt', '%f', '-out', output / 'full_matching_contigs.fna'])
    timings['total_seconds'] = time.monotonic() - start
    result = dict(requested_proteins=len(rows), proteins_with_candidates=len(found), unique_candidate_contigs=len(subjects),
                  alignment_rows=len(alignments), timings=timings, command=[str(x) for x in command],
                  tblastn_version=subprocess.check_output([tools['tblastn'], '-version'], text=True).strip(),
                  query_sha256=digest(queries), database_receipt_sha256=digest(cache / 'database.json'),
                  outputs=[dict(name=p.name, bytes=p.stat().st_size, sha256=digest(p)) for p in sorted(output.iterdir())
                           if p.is_file() and p.name in {'request.json', 'proteins.tsv', 'queries.faa',
                               'alignments.raw.tsv', 'alignments.tsv', 'matching_subjects.txt', 'full_matching_contigs.fna'}])
    save(output / 'complete.json', result)
    print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    run(json.loads(parser.parse_args().config.read_text()))
