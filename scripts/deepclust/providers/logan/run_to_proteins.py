#!/usr/bin/env python3
"""Search LOGAN contigs and recover Prodigal proteins overlapping TBLASTN hits."""
import argparse
import csv
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from scripts.deepclust.providers.logan.revalidate_current_contigs import prodigal, streamed_fasta

FIELDS = ['qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
          'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'qlen', 'slen', 'sframe']


def process_run(run, cfg, root):
    start = time.monotonic()
    out = root / run
    out.mkdir()
    url = cfg['contigs_url_template'].format(run=run)
    print(f'run={run} status=searching url={url}', flush=True)
    cmd = [cfg['tblastn'], '-query', cfg['query'], '-subject', '-',
           '-evalue', str(cfg['evalue']), '-seg', cfg['seg'],
           '-max_target_seqs', str(cfg['max_target_seqs']),
           '-num_threads', str(cfg['threads_per_run']), '-outfmt', '6 ' + ' '.join(FIELDS)]
    hits_path = out / 'tblastn.tsv'
    with (out/'search.log').open('x') as error, hits_path.open('x') as hits:
        fetch = subprocess.Popen([cfg['curl'], '--fail', '--location', '--silent', '--show-error',
                                  '--retry', str(cfg['retries']), '--max-time', str(cfg['download_timeout']), url],
                                 stdout=subprocess.PIPE, stderr=error)
        decode = subprocess.Popen([cfg['zstd'], '-d', '-c'], stdin=fetch.stdout,
                                  stdout=subprocess.PIPE, stderr=error)
        fetch.stdout.close()
        blast = subprocess.Popen(cmd, stdin=decode.stdout, stdout=hits, stderr=error)
        decode.stdout.close()
        blast_code = blast.wait(); decode_code = decode.wait(); fetch_code = fetch.wait()
    if blast_code or decode_code or fetch_code:
        raise RuntimeError(f'{run}: pipeline failed: curl={fetch_code}, zstd={decode_code}, tblastn={blast_code}')
    with hits_path.open() as handle:
        rows = list(csv.DictReader(handle, fieldnames=FIELDS, delimiter='\t'))
    wanted = {row['sseqid'] for row in rows}
    recovered, orfs = 0, 0
    if wanted:
        print(f'run={run} status=predicting hits={len(rows)} hit_contigs={len(wanted)}', flush=True)
        by_contig = {}
        for row in rows:
            by_contig.setdefault(row['sseqid'], []).append(row)
        with (out/'hit_contigs.fna').open('x') as dna_out, (out/'matching_proteins.faa').open('x') as protein_out, (out/'orf_matches.tsv').open('x', newline='') as table:
            writer = csv.writer(table, delimiter='\t', lineterminator='\n')
            writer.writerow(['run', 'query', 'contig', 'hit_start', 'hit_end', 'evalue', 'bitscore',
                             'protein_id', 'orf_start', 'orf_end', 'orf_strand', 'prodigal_header'])
            for header, dna in streamed_fasta(url, cfg):
                contig = header.split()[0]
                if contig not in wanted:
                    continue
                recovered += 1
                dna_out.write(f'>{header}\n{dna}\n')
                for gene_header, peptide, begin, end, strand in prodigal(cfg['prodigal'], contig, dna):
                    overlaps = []
                    for hit in by_contig[contig]:
                        hs, he = int(hit['sstart']), int(hit['send'])
                        if (1 if int(hit['sframe']) > 0 else -1) == strand and max(min(hs, he), begin) <= min(max(hs, he), end):
                            overlaps.append(hit)
                    if not overlaps or not peptide:
                        continue
                    protein_id = run + '|' + gene_header.split()[0]
                    protein_out.write(f'>{protein_id} {gene_header}\n{peptide}\n')
                    orfs += 1
                    for hit in overlaps:
                        writer.writerow([run, hit['qseqid'], contig, hit['sstart'], hit['send'], hit['evalue'],
                                         hit['bitscore'], protein_id, begin, end, strand, gene_header])
    result = {'run': run, 'url': url, 'hits': len(rows), 'hit_contigs': len(wanted),
              'recovered_hit_contigs': recovered, 'overlapping_proteins': orfs,
              'elapsed_seconds': round(time.monotonic()-start, 1)}
    print('run_result=' + json.dumps(result), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    with open(args.config) as handle:
        cfg = json.load(handle)
    root = Path(cfg['output']); root.mkdir()
    results, failures = [], []
    with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
        futures = {pool.submit(process_run, run, cfg, root): run for run in cfg['runs']}
        for future in as_completed(futures):
            try:
                results.append(future.result())
            except Exception as exc:
                failures.append({'run': futures[future], 'error': str(exc)})
                print('run_error=' + json.dumps(failures[-1]), flush=True)
    with (root/'summary.json').open('x') as handle:
        json.dump({'query': cfg['query'], 'runs': sorted(results, key=lambda x: x['run']),
                   'failures': failures, 'evalue': cfg['evalue']}, handle, indent=2)
        handle.write('\n')
    if failures:
        raise SystemExit(1)
    print('finished', flush=True)


if __name__ == '__main__':
    main()
