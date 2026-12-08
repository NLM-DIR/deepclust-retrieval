#!/usr/bin/env python3
"""Search proteins together by run against streamed LOGAN contigs.

All operational parameters, paths, tools, and the task count are explicit in a
JSON configuration. Worker outputs are temporary and are merged and removed by
the merge command. No complete assembly or BLAST database is written to disk.
"""
import argparse
import csv
from datetime import datetime, timezone
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys


def fasta(handle):
    header = None
    sequence = []
    for line in handle:
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(sequence).upper()
            header, sequence = line[1:].strip(), []
        elif header is not None:
            sequence.append(line.strip())
    if header is not None:
        yield header, ''.join(sequence).upper()


def read_fasta(path):
    with open(path) as handle:
        records = {}
        for header, sequence in fasta(handle):
            identifier = header.split()[0]
            if identifier in records:
                raise ValueError('Duplicate FASTA ID: ' + identifier)
            records[identifier] = sequence
        return records


def streamed_fasta(url, cfg):
    fetch = subprocess.Popen([cfg['curl'], '--fail', '--location', '--silent',
                              '--show-error', '--retry', str(cfg['retries']),
                              '--max-time', str(cfg['download_timeout']), url],
                             stdout=subprocess.PIPE)
    decode = subprocess.Popen([cfg['zstd'], '-d', '-c'], stdin=fetch.stdout,
                              stdout=subprocess.PIPE)
    fetch.stdout.close()
    try:
        with io.TextIOWrapper(decode.stdout, encoding='ascii') as handle:
            yield from fasta(handle)
    finally:
        decode.wait()
        fetch.wait()
    if fetch.returncode or decode.returncode:
        raise RuntimeError(f'download or decompression failed: {url}')


def blast(exe, query, subject, arguments):
    # An anonymous in-memory file avoids both disk writes and pipe capacity limits.
    read_fd = os.memfd_create('logan_query')
    try:
        with os.fdopen(os.dup(read_fd), 'wb') as handle:
            handle.write(query.encode('ascii'))
        os.lseek(read_fd, 0, os.SEEK_SET)
        cmd = [exe, '-query', f'/dev/fd/{read_fd}', '-subject', '-'] + arguments
        result = subprocess.run(cmd, input=subject, text=True, capture_output=True,
                                pass_fds=(read_fd,), check=False)
        if result.returncode:
            raise RuntimeError(f'{Path(exe).name} failed: {result.stderr[-1000:]}')
        return [x.split('\t') for x in result.stdout.splitlines() if x]
    finally:
        os.close(read_fd)


def prodigal(exe, contig, dna):
    result = subprocess.run([exe, '-i', '/dev/stdin', '-a', '/dev/stdout',
                             '-o', '/dev/null', '-p', 'meta', '-q'],
                            input=f'>{contig}\n{dna}\n', text=True,
                            capture_output=True, check=False)
    if result.returncode:
        raise RuntimeError(f'prodigal failed: {result.stderr[-1000:]}')
    genes = []
    for header, protein in fasta(io.StringIO(result.stdout)):
        parts = [x.strip() for x in header.split('#')]
        if len(parts) < 4:
            raise ValueError('Unexpected Prodigal FASTA header: ' + header)
        genes.append((header, protein.rstrip('*'), int(parts[1]), int(parts[2]), int(parts[3])))
    return genes


def pairwise(exe, query_id, query, subject_id, subject, arguments):
    rows = blast(exe, f'>{query_id}\n{query}\n', f'>{subject_id}\n{subject}\n',
                 arguments + ['-outfmt', '6 pident length qstart qend sstart send bitscore'])
    if not rows:
        return None
    best = max(rows, key=lambda r: float(r[6]))
    return dict(identity=best[0], length=int(best[1]), qstart=int(best[2]),
                qend=int(best[3]), sstart=int(best[4]), send=int(best[5]),
                bitscore=float(best[6]), coverage=100 * (abs(int(best[3])-int(best[2]))+1)/len(query))


FIELDS = ['protein_id', 'run', 'source_url', 'checked_utc', 'status', 'old_contig', 'new_contig',
          'old_protein_length', 'new_protein_length', 'protein_identity',
          'protein_query_coverage', 'protein_alignment_length', 'orf_start',
          'orf_end', 'orf_strand', 'prodigal_header', 'old_contig_length',
          'new_contig_length', 'contig_identity', 'contig_query_coverage',
          'contig_alignment_length', 'contig_old_start', 'contig_old_end',
          'contig_new_start', 'contig_new_end', 'qualifying_contigs',
          'qualifying_orfs', 'message']


def process_run(run, proteins, old_contigs, mapping, cfg):
    query = ''.join(f'>{name}\n{seq}\n' for name, seq in proteins.items())
    candidates = {name: {} for name in proteins}
    url = cfg['contigs_url_template'].format(run=run)
    batch = []

    def search_batch():
        if not batch:
            return
        subjects = ''.join('>' + h + '\n' + s + '\n' for h, s in batch)
        fields = '6 qseqid sseqid pident qstart qend sstart send bitscore'
        rows = blast(cfg['tblastn'], query, subjects,
                     ['-evalue', str(cfg['evalue']), '-seg', cfg['seg'],
                      '-max_target_seqs', str(cfg['max_target_seqs']), '-outfmt', fields])
        for row in rows:
            protein, contig = row[0], row[1]
            if protein not in proteins:
                raise ValueError('Unexpected query ID ' + protein)
            coverage = 100 * (abs(int(row[4])-int(row[3]))+1) / len(proteins[protein])
            if float(row[2]) >= cfg['identity_pct'] and coverage >= cfg['coverage_pct']:
                start, end = int(row[5]), int(row[6])
                candidates[protein].setdefault(contig, []).append((start, end))
        batch.clear()

    for header, sequence in streamed_fasta(url, cfg):
        batch.append((header, sequence))
        if len(batch) >= cfg['batch_contigs']:
            search_batch()
    search_batch()
    wanted = {contig for matches in candidates.values() for contig in matches}
    found = {}
    if wanted:
        for header, sequence in streamed_fasta(url, cfg):
            identifier = header.split()[0]
            if identifier in wanted:
                if identifier in found:
                    raise ValueError('Duplicate contig ID ' + identifier)
                found[identifier] = sequence
        if set(found) != wanted:
            raise ValueError('Selected contigs not recovered: ' + ','.join(sorted(wanted-set(found))))
    genes = {name: prodigal(cfg['prodigal'], name, seq) for name, seq in found.items()}
    result = []
    for protein, old_protein in proteins.items():
        original_id = mapping[protein]
        old_dna = old_contigs[original_id]
        matches = candidates[protein]
        rows = []
        for contig, hsps in matches.items():
            dna = found[contig]
            nt = pairwise(cfg['blastn'], 'old', old_dna, 'new', dna,
                          ['-task', 'blastn', '-evalue', str(cfg['evalue'])])
            for header, peptide, start, end, strand in genes[contig]:
                if not peptide or not any((1 if b > a else -1) == strand and
                    max(min(a,b),start) <= min(max(a,b),end) for a,b in hsps):
                    continue
                aa = pairwise(cfg['blastp'], protein, old_protein, 'orf', peptide,
                              ['-seg', cfg['seg'], '-evalue', str(cfg['evalue'])])
                if not aa or float(aa['identity']) < cfg['identity_pct'] or aa['coverage'] < cfg['coverage_pct']:
                    continue
                row = dict(protein_id=protein, run=run, old_contig=original_id,
                    new_contig=contig, old_protein_length=len(old_protein),
                    new_protein_length=len(peptide), protein_identity=aa['identity'],
                    protein_query_coverage=f"{aa['coverage']:.2f}", protein_alignment_length=aa['length'],
                    orf_start=start, orf_end=end, orf_strand=strand, prodigal_header=header,
                    old_contig_length=len(old_dna), new_contig_length=len(dna),
                    qualifying_contigs=len(matches))
                if nt:
                    row.update(contig_identity=nt['identity'], contig_query_coverage=f"{nt['coverage']:.2f}",
                        contig_alignment_length=nt['length'], contig_old_start=nt['qstart'],
                        contig_old_end=nt['qend'], contig_new_start=nt['sstart'], contig_new_end=nt['send'])
                rows.append((row, peptide, dna))
        if rows:
            for row, peptide, dna in rows:
                row.update(status='ambiguous' if len(rows)>1 else 'matched', qualifying_orfs=len(rows))
                result.append((row, peptide, dna))
        elif matches:
            for contig in matches:
                dna = found[contig]
                nt = pairwise(cfg['blastn'], 'old', old_dna, 'new', dna,
                              ['-task', 'blastn', '-evalue', str(cfg['evalue'])])
                row = dict(protein_id=protein, run=run, old_contig=original_id,
                    new_contig=contig, old_protein_length=len(old_protein),
                    old_contig_length=len(old_dna), new_contig_length=len(dna),
                    qualifying_contigs=len(matches), qualifying_orfs=0,
                    status='no_qualifying_orf')
                if nt:
                    row.update(contig_identity=nt['identity'], contig_query_coverage=f"{nt['coverage']:.2f}",
                        contig_alignment_length=nt['length'], contig_old_start=nt['qstart'],
                        contig_old_end=nt['qend'], contig_new_start=nt['sstart'], contig_new_end=nt['send'])
                result.append((row, '', dna))
        else:
            result.append((dict(protein_id=protein, run=run, old_contig=original_id,
                old_protein_length=len(old_protein), old_contig_length=len(old_dna),
                qualifying_contigs=0, qualifying_orfs=0,
                status='no_qualifying_contig'), '', ''))
    return result


def worker(cfg, task):
    proteins = read_fasta(cfg['proteins_fasta'])
    proteins = {k: v.rstrip('*') for k,v in proteins.items()}
    old_contigs = read_fasta(cfg['original_contigs_fasta'])
    with open(cfg['protein_contig_map']) as handle:
        mapping = {r['protein_id']: r['contig_id'] for r in csv.DictReader(handle, delimiter='\t')}
    runs = {}
    for name, sequence in proteins.items():
        if not re.fullmatch(r'(?:SRR|ERR|DRR)\d+_\d+_\d+', name):
            raise ValueError('Invalid LOGAN protein ID ' + name)
        if not sequence or name not in mapping or mapping[name] not in old_contigs:
            raise ValueError('Missing sequence or original contig for ' + name)
        runs.setdefault(name.split('_')[0], {})[name] = sequence
    selected = sorted(runs)[task-1::cfg['tasks']]
    prefix = Path(cfg['temporary_prefix'] + f'.{task:03d}')
    with open(str(prefix)+'.tsv', 'x') as table, open(str(prefix)+'.faa', 'x') as aa, open(str(prefix)+'.fna', 'x') as nt:
        writer = csv.DictWriter(table, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for run in selected:
            print(f'task {task}: start {run} ({len(runs[run])} proteins)', flush=True)
            try:
                result = process_run(run, runs[run], old_contigs, mapping, cfg)
            except Exception as error:
                result = [(dict(protein_id=name, run=run, status='error', message=str(error)), '', '') for name in runs[run]]
            for row, peptide, dna in result:
                row['source_url'] = cfg['contigs_url_template'].format(run=run)
                row['checked_utc'] = datetime.now(timezone.utc).isoformat(timespec='seconds')
                writer.writerow(row)
                if dna:
                    key = f"{row['protein_id']}|{row['new_contig']}|{row.get('orf_start','NA')}-{row.get('orf_end','NA')}|{row.get('orf_strand','NA')}"
                if peptide:
                    aa.write(f'>{key}\n{peptide}\n')
                if dna:
                    nt.write(f'>{key}\n{dna}\n')
            table.flush(); aa.flush(); nt.flush()
            print(f'task {task}: finish {run}: '+','.join(sorted({row[0]['status'] for row in result})), flush=True)
    with open(str(prefix)+'.done', 'x') as done:
        done.write(f'{task}\n')


def merge(cfg):
    temporary = [Path(cfg['temporary_prefix']+f'.{i:03d}'+ext)
                 for i in range(1, cfg['tasks']+1) for ext in ('.tsv','.faa','.fna','.done')]
    outputs = [Path(cfg[x]) for x in ('output_table','output_proteins','output_contigs')]
    if any(p.exists() for p in outputs):
        raise FileExistsError('Final output already exists')
    proteins = read_fasta(cfg['proteins_fasta'])
    runs = sorted({p.split('_')[0] for p in proteins})
    seen = set()
    with outputs[0].open('x') as table, outputs[1].open('x') as aa, outputs[2].open('x') as nt:
        writer = csv.DictWriter(table, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for i in range(1,cfg['tasks']+1):
            prefix = cfg['temporary_prefix']+f'.{i:03d}'
            if any(not Path(prefix+ext).is_file() for ext in ('.tsv','.faa','.fna','.done')):
                missing_runs = set(runs[i-1::cfg['tasks']])
                for protein in proteins:
                    run = protein.split('_')[0]
                    if run in missing_runs:
                        writer.writerow(dict(protein_id=protein, run=run,
                            source_url=cfg['contigs_url_template'].format(run=run),
                            status='worker_failed', message='Worker did not complete'))
                        seen.add(protein)
                continue
            with open(prefix+'.tsv') as handle:
                for row in csv.DictReader(handle,delimiter='\t'):
                    if row['protein_id'] not in proteins:
                        raise ValueError('Unexpected protein in worker result')
                    seen.add(row['protein_id']);writer.writerow(row)
            for ext, output in (('.faa',aa),('.fna',nt)):
                with open(prefix+ext) as handle:
                    for line in handle:output.write(line)
    if seen != set(proteins):
        raise ValueError('Worker results do not cover every input protein')
    removed = 0
    for p in temporary:
        if p.is_file():
            p.unlink(); removed += 1
    print('merged',len(seen),'proteins; removed',removed,'temporary files')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--task', type=int)
    parser.add_argument('--merge', action='store_true')
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    if args.merge:
        merge(cfg)
    elif args.task and 1 <= args.task <= cfg['tasks']:
        worker(cfg, args.task)
    else:
        parser.error('supply --merge or a valid --task')


if __name__ == '__main__':
    main()
