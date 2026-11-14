#!/usr/bin/env python3
"""Validate shard replays and compare recovered proteins with the saved member filter."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import csv
import json
from pathlib import Path

from scripts.deepclust.search.replay_search_context import digest


def compare_rows(original, replay, expected, columns):
    original_set = {tuple(r[k] for k in columns) for r in original}
    replay_set = {tuple(r[k] for k in columns) for r in replay}
    by_subject = {}
    for row in replay:
        by_subject.setdefault(row['sseqid'], []).append(row)
    proteins = []
    for accession, target in sorted(expected.items()):
        hits = by_subject.get(accession, [])
        exact = any(all(r[k] == target[k] for k in columns) for r in hits)
        proteins.append(dict(accession=accession, recovered=bool(hits),
                             identical_all_original_fields=exact,
                             expected_evalue=target['evalue'],
                             expected_bitscore=target['bitscore'], replay_hits=hits))
    return dict(original_rows=len(original_set), replay_rows=len(replay_set),
                original_rows_not_preserved=len(original_set - replay_set),
                added_rows=len(replay_set - original_set), proteins=proteins)


def read_rows(path, columns):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream, delimiter='\t', fieldnames=columns))


def verify_command(original, replay, extra_options):
    expected = list(original)
    for flag in ('--out', '--tmpdir'):
        expected[expected.index(flag) + 1] = replay[replay.index(flag) + 1]
    if expected + extra_options != replay:
        raise ValueError('Replay changes more than output/scratch paths and declared options')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    manifest = json.loads(Path(config['manifest']).read_text())
    columns = manifest['columns']
    with Path(config['filtered_only_hits']).open() as stream:
        filtered = {r['sseqid']: r for r in csv.DictReader(stream, delimiter='\t')}
    presence = json.loads(Path(config['source_presence']).read_text())['records']
    expected = {}
    for row in presence:
        expected.setdefault(row['source_volume'], {})[row['accession']] = filtered[row['accession']]
    results = []
    seen = set()
    for receipt_path in config['receipts']:
        path = Path(receipt_path)
        receipt = json.loads(path.read_text())
        if receipt['returncode'] != 0:
            raise ValueError('Unsuccessful replay')
        original_path = Path(receipt['task']['original_receipt'])
        if digest(original_path) != receipt['original_receipt_sha256']:
            raise ValueError('Original receipt changed')
        original = json.loads(original_path.read_text())
        if receipt['task']['extra_options'] != config['extra_options']:
            raise ValueError('Unexpected experimental options')
        verify_command(original['command'], receipt['command'], config['extra_options'])
        prefix = original['volume']['prefix']
        if prefix in seen:
            raise ValueError('Duplicate source volume')
        seen.add(prefix)
        output = Path(receipt['command'][receipt['command'].index('--out') + 1])
        if digest(output) != receipt['output_sha256']:
            raise ValueError('Replay output changed')
        original_hits = original_path.parent / 'hits.tsv'
        if digest(original_hits) != original['sha256']:
            raise ValueError('Original shard output changed')
        result = compare_rows(read_rows(original_hits, columns), read_rows(output, columns), expected[prefix], columns)
        result.update(source_volume=prefix, receipt=str(path), receipt_sha256=digest(path),
                      elapsed_seconds=receipt['elapsed_seconds'],
                      extra_options=receipt['task']['extra_options'])
        results.append(result)
    if seen != set(expected):
        raise ValueError('Not all expected source shards have completed')
    proteins = [r for shard in results for r in shard['proteins']]
    if len(proteins) != len(filtered) or {r['accession'] for r in proteins} != set(filtered):
        raise ValueError('Protein set mismatch')
    summary = dict(status='complete', source_shards=len(results), requested_proteins=len(filtered),
                   recovered=sum(r['recovered'] for r in proteins),
                   identical_all_original_fields=sum(r['identical_all_original_fields'] for r in proteins),
                   still_missing=[r['accession'] for r in proteins if not r['recovered']],
                   original_rows=sum(r['original_rows'] for r in results),
                   replay_rows=sum(r['replay_rows'] for r in results),
                   original_rows_not_preserved=sum(r['original_rows_not_preserved'] for r in results),
                   added_rows=sum(r['added_rows'] for r in results), shards=results,
                   input_sha256={k:digest(config[k]) for k in ('manifest','filtered_only_hits','source_presence')},
                   config_sha256=digest(args.config), script_sha256=digest(__file__))
    summary['extra_options'] = config['extra_options']
    Path(config['output']).write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('shards','input_sha256')}, indent=2))


if __name__ == '__main__':
    main()
