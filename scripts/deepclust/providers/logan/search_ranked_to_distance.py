#!/usr/bin/env python3
"""Search ranked LOGAN runs up to an explicit STAT distance, using few files."""
import argparse
import csv
import heapq
import io
import json
import subprocess
import sys
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow.parquet as pq
from scripts.deepclust.providers.logan.revalidate_current_contigs import prodigal, streamed_fasta
from scripts.deepclust.providers.logan.run_to_proteins import FIELDS


def rows(path, batch_rows):
    for batch in pq.ParquetFile(path).iter_batches(batch_size=batch_rows, columns=['target_run', 'distance'], use_threads=False):
        yield from zip(batch.column(0).to_pylist(), batch.column(1).to_pylist())


def search(run, cfg):
    started = time.monotonic()
    url = cfg['contigs_url_template'].format(run=run)
    cmd = [cfg['tblastn'], '-query', cfg['query'], '-subject', '-', '-evalue', str(cfg['evalue']),
           '-seg', cfg['seg'], '-max_target_seqs', str(cfg['max_target_seqs']),
           '-num_threads', str(cfg['threads_per_run']), '-outfmt', '6 ' + ' '.join(FIELDS)]
    fetch = subprocess.Popen([cfg['curl'], '--fail', '--location', '--silent', '--show-error',
                              '--retry', str(cfg['retries']), '--max-time', str(cfg['download_timeout']), url],
                             stdout=subprocess.PIPE, stderr=sys.stderr)
    decode = subprocess.Popen([cfg['zstd'], '-d', '-c'], stdin=fetch.stdout, stdout=subprocess.PIPE, stderr=sys.stderr)
    fetch.stdout.close()
    blast = subprocess.Popen(cmd, stdin=decode.stdout, stdout=subprocess.PIPE, stderr=sys.stderr)
    decode.stdout.close()
    output, _ = blast.communicate()
    dc, fc = decode.wait(), fetch.wait()
    if blast.returncode or dc or fc:
        raise RuntimeError(f'curl={fc}, zstd={dc}, tblastn={blast.returncode}')
    hits = list(csv.DictReader(io.StringIO(output.decode()), fieldnames=FIELDS, delimiter='\t'))
    grouped = {}
    for hit in hits:
        grouped.setdefault(hit['sseqid'], []).append(hit)
    contigs, proteins, matches = [], [], []
    if grouped:
        for header, dna in streamed_fasta(url, cfg):
            contig = header.split()[0]
            if contig not in grouped:
                continue
            contigs.append((header, dna))
            for gene_header, peptide, begin, end, strand in prodigal(cfg['prodigal'], contig, dna):
                overlaps = []
                for hit in grouped[contig]:
                    a, b = int(hit['sstart']), int(hit['send'])
                    if (1 if int(hit['sframe']) > 0 else -1) == strand and max(min(a, b), begin) <= min(max(a, b), end):
                        overlaps.append(hit)
                if peptide and overlaps:
                    protein_id = run+'|'+gene_header.split()[0]
                    proteins.append((protein_id, gene_header, peptide))
                    for hit in overlaps:
                        matches.append((hit, protein_id, begin, end, strand, gene_header))
    return {'hits': hits, 'contigs': contigs, 'proteins': proteins, 'matches': matches,
            'elapsed': round(time.monotonic()-started, 1)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    with open(args.config) as f:
        cfg = json.load(f)
    with open(cfg['search_config']) as f:
        search_cfg = json.load(f)
    root = Path(cfg['output']); root.mkdir()
    started = time.monotonic(); candidates = {}
    print('loading contig candidates', flush=True)
    with open(cfg['candidate_contigs'], newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            candidates[row['accession']] = row['v1_0_status']
    seen = set(search_cfg['runs'])
    with open(cfg['previous_runs'], newline='') as handle:
        seen.update(row['run'] for row in csv.DictReader(handle, delimiter='\t'))
    print(f'candidate_runs={len(candidates)} already_searched={len(seen)}', flush=True)
    paths = sorted(Path(cfg['distance_dir']).glob('*.parquet'))
    streams = [iter(rows(path, cfg['ranking_batch_rows'])) for path in paths]
    queue = []
    for i, stream in enumerate(streams):
        try:
            acc, distance = next(stream); heapq.heappush(queue, (distance, i, acc))
        except StopIteration:
            pass
    print(f'query_result_streams={len(queue)} ranking_started max_distance={cfg["max_distance"]}', flush=True)
    pending = deque(); submitted = completed = failed = hit_runs = 0
    with (root/'ranked_runs.tsv').open('x', newline='') as rs, (root/'tblastn_hits.tsv').open('x', newline='') as hs, (root/'orf_matches.tsv').open('x', newline='') as ms, (root/'hit_contigs.fna').open('x') as dnaout, (root/'matching_proteins.faa').open('x') as protout:
        ranks = csv.writer(rs, delimiter='\t', lineterminator='\n')
        hw = csv.writer(hs, delimiter='\t', lineterminator='\n')
        mw = csv.writer(ms, delimiter='\t', lineterminator='\n')
        ranks.writerow(['run','closest_query','distance','v1_0_status','status','hits','hit_contigs','overlapping_proteins','error'])
        hw.writerow(['run']+FIELDS)
        mw.writerow(['run','query','contig','hit_start','hit_end','evalue','bitscore','protein_id','orf_start','orf_end','orf_strand','prodigal_header'])

        def collect(item):
            nonlocal completed, failed, hit_runs
            run, query, distance, future = item
            try:
                result = future.result()
                for hit in result['hits']:
                    hw.writerow([run]+[hit[k] for k in FIELDS])
                for header, dna in result['contigs']:
                    dnaout.write(f'>{run}|{header}\n{dna}\n')
                for pid, gene_header, sequence in result['proteins']:
                    protout.write(f'>{pid} {gene_header}\n{sequence}\n')
                for hit, pid, begin, end, strand, gh in result['matches']:
                    mw.writerow([run,hit['qseqid'],hit['sseqid'],hit['sstart'],hit['send'],hit['evalue'],hit['bitscore'],pid,begin,end,strand,gh])
                count = len(result['hits']); hit_runs += bool(count)
                ranks.writerow([run,query,f'{distance:.12g}',candidates[run],'complete',count,len(result['contigs']),len(result['proteins']),''])
                print(f'completed_run={run} distance={distance:.12g} hits={count} proteins={len(result["proteins"])} seconds={result["elapsed"]}', flush=True)
            except Exception as exc:
                failed += 1
                ranks.writerow([run,query,f'{distance:.12g}',candidates[run],'error','','','',str(exc)])
                print(f'error_run={run} error={exc}', flush=True)
            completed += 1
            for handle in (rs,hs,ms,dnaout,protout):handle.flush()
            print(f'progress submitted={submitted} completed={completed} hit_runs={hit_runs} failed={failed} elapsed_seconds={time.monotonic()-started:.1f}', flush=True)

        with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
            while queue:
                distance, i, acc = heapq.heappop(queue)
                if distance > cfg['max_distance']:
                    break
                try:
                    nxt, value = next(streams[i]); heapq.heappush(queue, (value, i, nxt))
                except StopIteration:
                    pass
                if acc == paths[i].stem or acc in seen or acc not in candidates:
                    continue
                seen.add(acc); submitted += 1
                print(f'submitted_run={acc} query={paths[i].stem} distance={distance:.12g}', flush=True)
                pending.append((acc,paths[i].stem,distance,pool.submit(search,acc,search_cfg)))
                if len(pending) >= cfg['workers']:
                    collect(pending.popleft())
            while pending:
                collect(pending.popleft())
    summary = {'max_distance':cfg['max_distance'],'submitted':submitted,'completed':completed,'hit_runs':hit_runs,
               'failed':failed,'elapsed_seconds':round(time.monotonic()-started,1)}
    with (root/'summary.json').open('x') as f:json.dump(summary,f,indent=2);f.write('\n')
    print('finished '+json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
