#!/usr/bin/env python3
"""Search globally ranked STAT candidates until consecutive runs have no hits."""
import argparse
import csv
import heapq
import json
import time
from pathlib import Path

import pyarrow.parquet as pq
from scripts.deepclust.providers.logan.run_to_proteins import process_run


def rows(path, batch_rows):
    parquet = pq.ParquetFile(path)
    for batch in parquet.iter_batches(batch_size=batch_rows, columns=['target_run', 'distance'], use_threads=False):
        yield from zip(batch.column(0).to_pylist(), batch.column(1).to_pylist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    with open(args.config) as handle:
        cfg = json.load(handle)
    with open(cfg['search_config']) as handle:
        search_cfg = json.load(handle)
    root = Path(cfg['output']); root.mkdir()
    start = time.monotonic()
    candidates = {}
    print('loading contig candidates', flush=True)
    with open(cfg['candidate_contigs'], newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            candidates[row['accession']] = row['v1_0_status']
    print(f'candidate_runs={len(candidates)} elapsed_seconds={time.monotonic()-start:.1f}', flush=True)
    paths = sorted(Path(cfg['distance_dir']).glob('*.parquet'))
    streams = [iter(rows(path, cfg['ranking_batch_rows'])) for path in paths]
    queue = []
    for i, stream in enumerate(streams):
        try:
            acc, distance = next(stream)
            heapq.heappush(queue, (distance, i, acc))
        except StopIteration:
            pass
    print(f'query_result_streams={len(queue)} ranking_started', flush=True)
    seen = set(cfg['already_searched'])
    consecutive_misses = 0
    tested = 0
    with (root/'ranked_runs.tsv').open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['run', 'closest_query', 'distance', 'v1_0_status', 'hits', 'hit_contigs', 'overlapping_proteins', 'consecutive_no_hit'])
        handle.flush()
        while queue and consecutive_misses < cfg['consecutive_no_hits']:
            distance, i, acc = heapq.heappop(queue)
            try:
                nxt, value = next(streams[i])
                heapq.heappush(queue, (value, i, nxt))
            except StopIteration:
                pass
            if acc == paths[i].stem or acc in seen or acc not in candidates:
                continue
            if tested >= cfg['max_runs_before_file_limit_review']:
                print('stopped_before_file_count_limit tested='+str(tested), flush=True)
                break
            seen.add(acc)
            print(f'next_run={acc} closest_query={paths[i].stem} distance={distance:.12g}', flush=True)
            try:
                result = process_run(acc, search_cfg, root)
            except Exception as exc:
                print('stopped_on_error run='+acc+' error='+str(exc), flush=True)
                raise
            tested += 1
            consecutive_misses = consecutive_misses + 1 if result['hits'] == 0 else 0
            writer.writerow([acc, paths[i].stem, f'{distance:.12g}', candidates[acc], result['hits'],
                             result['hit_contigs'], result['overlapping_proteins'], consecutive_misses])
            handle.flush()
            print(f'tested={tested} consecutive_no_hit={consecutive_misses}', flush=True)
    summary = {'tested': tested, 'consecutive_no_hit': consecutive_misses,
               'stop_rule_reached': consecutive_misses >= cfg['consecutive_no_hits'],
               'elapsed_seconds': round(time.monotonic()-start, 1)}
    with (root/'summary.json').open('x') as handle:
        json.dump(summary, handle, indent=2); handle.write('\n')
    print('finished '+json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
