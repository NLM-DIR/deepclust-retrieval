#!/usr/bin/env python3
"""Wait for a validated MGnify index, then benchmark bounded metadata lookups."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
import argparse
import bisect
import fcntl
import hashlib
import json
from pathlib import Path
import resource
import time

import pyarrow.parquet as pq
from scripts.deepclust.providers.mgnify.mgnify_global_index import GlobalIndex, COLUMNS, identity
from scripts.deepclust.common.nucleotide_common import now, write_json


def benchmark_normalized(cfg):
    from scripts.deepclust.providers.mgnify.mgnify_scaffold_index import ScaffoldIndex
    root=Path(cfg['index']);output=Path(cfg['output']);started=time.monotonic()
    report=dict(status='waiting_for_index',configuration=cfg,started=now(),
                code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    write_json(output,report)
    while not (root/'complete.json').exists():
        if time.monotonic()-started>cfg['wait_timeout_seconds']:raise TimeoutError('Index completion did not arrive')
        # The builder uses flock, not a process-ID guess.
        with Path(cfg.get('builder_lock_file',root/'build.lock')).open('r') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:pass
            else:
                if not (root/'complete.json').exists():raise RuntimeError('Index builder stopped without completion')
        time.sleep(cfg['poll_seconds'])
    ids=json.loads(Path(cfg['sample_ids_file']).read_text())['sample_ids']
    if len(set(ids))<max(cfg['batch_sizes']):raise ValueError('Insufficient unique benchmark IDs')
    ids=list(dict.fromkeys(ids))[:max(cfg['batch_sizes'])]
    before=time.monotonic();index=ScaffoldIndex(root)
    report.update(status='benchmarking',index_open_seconds=time.monotonic()-before,
        source=index.receipt['source'],tables=index.receipt['tables'],index_counts=index.receipt['counts'],
        input_ids_sha256=hashlib.sha256(json.dumps(ids).encode()).hexdigest(),
        cache_note='First pass and repeat; OS/NFS caches are not flushed.',measurements=[])
    write_json(output,report)
    for size in cfg['batch_sizes']:
        for repeat in range(cfg['repeats']):
            before=time.monotonic();result,stats=index.lookup(ids[:size]);seconds=time.monotonic()-before
            if not all(result[p] for p in ids[:size]):raise ValueError('Previously verified protein absent from index')
            report['measurements'].append(dict(batch_size=size,repeat=repeat+1,seconds=seconds,
                distinct_links=sum(map(len,result.values())),**stats))
            write_json(output,report)
    negative=index.links.ends[-1]+1
    if index.lookup([negative])[0][negative]:raise ValueError('Negative control returned records')
    report.update(status='complete',finished=now(),negative_control=negative,
        peak_process_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        validation_scope='Completed index and source identities; known-present IDs and negative control. No independent rescan of original metadata. Correctness is separately covered by fixtures.')
    write_json(output,report);return report


def benchmark(cfg):
    if cfg.get('index_kind')=='normalized':return benchmark_normalized(cfg)
    output = Path(cfg['output'])
    index_path = Path(cfg['index'])
    receipt = Path(str(index_path) + '.complete.json')
    started = time.monotonic()
    report = dict(status='waiting_for_index', configuration=cfg, started=now(),
                  code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    write_json(output, report)
    while not receipt.exists():
        if time.monotonic() - started > cfg['wait_timeout_seconds']:
            raise TimeoutError('Index completion receipt did not arrive')
        with Path(str(index_path) + '.lock').open('r') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                pass
            else:
                if not receipt.exists():
                    raise RuntimeError('Index builder stopped without completion receipt')
        time.sleep(cfg['poll_seconds'])
    before = time.monotonic()
    index = GlobalIndex(index_path, cfg['metadata_file'])
    report.update(status='benchmarking', open_seconds=time.monotonic()-before,
                  source=index.receipt['source'], index=index.receipt['index'],
                  cache_note='First pass and repeat; OS/NFS caches are not flushed. Not a controlled cold-cache test.',
                  lookup_code_sha256=hashlib.sha256(Path(__file__).with_name('mgnify_global_index.py').read_bytes()).hexdigest())
    # Read only protein IDs to choose a deterministic sample spread across the release.
    count = min(cfg['sample_groups'], index.metadata.num_row_groups)
    groups = sorted({i*(index.metadata.num_row_groups-1)//max(1,count-1) for i in range(count)})
    ids = []
    seen = set()
    expected = []
    for group in groups:
        column = index.metadata.read_row_group(group, columns=['protein_id'])['protein_id']
        found = 0
        for offset, value in enumerate(column.to_pylist()):
            if value not in seen:
                ids.append(value);seen.add(value)
                expected.append((value, index.source_starts[group]+offset))
                found += 1
                if found == cfg['ids_per_group']:
                    break
    if len(ids) < max(cfg['batch_sizes']):
        raise ValueError('Source sample does not supply requested batch size')
    report.update(sample_ids=ids, sample_source_groups=groups, measurements=[])
    write_json(output, report)
    largest = None
    for size in cfg['batch_sizes']:
        selected = ids[:size]
        for repeat in range(cfg['repeats']):
            before = time.monotonic()
            result, stats = index.lookup(selected)
            seconds = time.monotonic()-before
            if not all(result[p] for p in selected):
                raise ValueError('A sampled existing protein was not recovered')
            report['measurements'].append(dict(batch_size=size, repeat=repeat+1,
                seconds=seconds, proteins_per_second=size/seconds,
                occurrences=sum(map(len,result.values())), **stats))
            write_json(output, report)
        if size == max(cfg['batch_sizes']):
            largest = result
    # Independent random-access reread of every returned row, outside timed sections.
    checks = {}
    for protein, rows in largest.items():
        for row in rows:
            pos = row['source_row']
            group = bisect.bisect_right(index.source_starts, pos)-1
            checks.setdefault(group, []).append(row)
    checked = 0
    for group, rows in checks.items():
        table = index.metadata.read_row_group(group, columns=COLUMNS)
        for row in rows:
            offset = row['source_row']-index.source_starts[group]
            actual = table.slice(offset, 1).to_pylist()[0]
            if actual != {k:row[k] for k in COLUMNS}:
                raise ValueError('Returned metadata differs from source row')
            checked += 1
    returned = {(p,r['source_row']) for p,rows in largest.items() for r in rows}
    if not {(p,pos) for p,pos in expected if p in largest}.issubset(returned):
        raise ValueError('A sampled source occurrence was omitted')
    column = index.metadata.schema_arrow.get_field_index('protein_id')
    absent = 1+max(index.metadata.metadata.row_group(g).column(column).statistics.max
                   for g in range(index.metadata.num_row_groups))
    negative, _ = index.lookup([absent])
    if negative[absent]:
        raise ValueError('Out-of-range negative control returned occurrences')
    if identity(cfg['metadata_file']) != index.receipt['source']:
        raise ValueError('Source changed during benchmark')
    report.update(status='complete', finished=now(), validated_returned_rows=checked,
                  negative_control=absent, peak_process_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                  validation_scope='Every returned metadata row checked; sampled source occurrences recovered. No independent full-release scan for omitted occurrences.')
    write_json(output, report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    try:
        report = benchmark(cfg)
    except Exception as exc:
        path = Path(cfg['output'])
        report = json.loads(path.read_text()) if path.exists() else {}
        report.update(status='failed', error=str(exc), finished=now())
        write_json(path, report)
        raise
    print(json.dumps({k:report[k] for k in ('status','measurements','validated_returned_rows','peak_process_rss_bytes') if k in report}, indent=2))


if __name__ == '__main__':
    main()
