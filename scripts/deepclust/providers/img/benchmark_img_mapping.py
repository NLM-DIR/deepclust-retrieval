#!/usr/bin/env python3
"""Benchmark configured IMG mapping concurrency against verified relationships."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import json
from pathlib import Path
import statistics
import time

from scripts.deepclust.providers.img.img_parallel_mapping import ParallelMapper
from scripts.deepclust.common.nucleotide_common import write_json, now, Unresolved


def run(cfg):
    output = Path(cfg['benchmark_output']); output.mkdir(parents=True,exist_ok=True)
    settings = json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
    samples = json.loads(Path(cfg['benchmark_samples']).read_text())
    results = []
    for workers in cfg['benchmark_workers']:
        # Benchmark real HTTP lookups while retaining their verified mappings.
        mapper = ParallelMapper(dict(cfg,read_mapping_cache=False),settings,workers)
        started = time.monotonic(); responses = []
        try:
            for start in range(0,len(samples),workers):
                chunk = samples[start:start+workers]
                mapped = mapper.map_rows(chunk)
                for sample,response in zip(chunk,mapped):
                    actual = {(x['scaffold'],x['length']) for x in response['links']}
                    if actual != {(sample['scaffold'],sample['length'])}:
                        raise ValueError('Benchmark mapping disagrees with verified relationship')
                responses.extend(mapped)
            elapsed = time.monotonic()-started
            result = dict(workers=workers,requests=len(samples),seconds=elapsed,
                mappings_per_second=len(samples)/elapsed,
                median_request_seconds=statistics.median(x['seconds'] for x in responses),
                maximum_request_seconds=max(x['seconds'] for x in responses),errors=0)
            results.append(result)
            write_json(output/'results.json',dict(updated=now(),results=results))
            print(json.dumps(result),flush=True)
        except Exception as error:
            failure = dict(updated=now(),results=results,failed_workers=workers,
                failure=error.reason if isinstance(error,Unresolved) else type(error).__name__,
                stopped_on_first_error=True)
            write_json(output/'results.json',failure);print(json.dumps(failure),flush=True)
            raise SystemExit(1) from None
        finally:
            mapper.close()
    best = max(results,key=lambda r:r['mappings_per_second'])
    write_json(output/'completion.json',dict(completed=now(),results=results,best_workers=best['workers'],
        sampled_relationships=len(samples),read_only_requests=True))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
