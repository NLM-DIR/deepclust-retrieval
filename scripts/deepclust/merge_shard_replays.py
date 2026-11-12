#!/usr/bin/env python3
"""Publish a validated merge using explicit shard replays, preserving the prior merge."""
import argparse
from collections import Counter
from datetime import datetime
import fcntl
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil

from replay_search_context import digest
from summarize_search_context import verify_command


def now():
    return datetime.now().astimezone().isoformat()


def require_preserved(old_rows, new_rows):
    missing = old_rows - new_rows
    if missing:
        raise ValueError(f'Replay loses or changes {sum(missing.values())} original rows')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    run, backup = Path(config['run']), Path(config['backup'])
    lock = (run / 'merge_replays.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    receipt_path = run / config['receipt_name']
    if receipt_path.exists() or backup.exists():
        raise ValueError('Existing revision/backup; refusing overwrite')
    old_summary = json.loads((run / 'summary.json').read_text())
    if digest(run / 'diamond.tsv') != config['expected_original_sha256']:
        raise ValueError('Original merged output fingerprint differs')
    if old_summary['sha256'] != config['expected_original_sha256']:
        raise ValueError('Original summary fingerprint differs')
    manifest = json.loads((run / 'manifest.json').read_text())
    columns = manifest['columns']
    spec = importlib.util.spec_from_file_location('original_merger', config['coverage_module'])
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    replacements = {}
    for name in config['replay_receipts']:
        path = Path(name)
        replay = json.loads(path.read_text())
        original_path = Path(replay['task']['original_receipt'])
        original = json.loads(original_path.read_text())
        if digest(original_path) != replay['original_receipt_sha256'] or replay['returncode']:
            raise ValueError('Invalid replay source/completion')
        if replay['task']['extra_options'] != config['extra_options']:
            raise ValueError('Unexpected replay options')
        verify_command(original['command'], replay['command'], config['extra_options'])
        prefix = original['volume']['prefix']
        if prefix in replacements:
            raise ValueError('Duplicate replacement shard')
        output = Path(replay['command'][replay['command'].index('--out') + 1])
        if digest(output) != replay['output_sha256']:
            raise ValueError('Replay output fingerprint differs')
        replacements[prefix] = (path, replay, output)
    volume_prefixes = {v['prefix'] for v in manifest['volumes']}
    if not set(replacements) <= volume_prefixes:
        raise ValueError('Replay contains unknown source volume')
    selected = []
    new_rows = []
    old_source_rows = []
    qcoverage, scoverage = Counter(), Counter()
    full_q = full_s = full_both = 0
    for i, volume in enumerate(manifest['volumes']):
        folder = run / f'shard_{i:02d}'
        original = json.loads((folder / 'complete.json').read_text())
        original_file = folder / 'hits.tsv'
        source = original_file
        if original['status'] != 'complete' or original['volume'] != volume:
            raise ValueError('Incomplete/mismatched original shard')
        if digest(original_file) != original['sha256']:
            raise ValueError('Original shard changed')
        rows = original_file.read_bytes().splitlines(keepends=True)
        if len(rows) != original['alignment_rows']:
            raise ValueError('Original shard row count differs')
        old_source_rows.extend(rows)
        provenance = dict(task=i+1, volume=volume['prefix'], source=str(source),
                          receipt=str(folder / 'complete.json'), receipt_sha256=digest(folder / 'complete.json'),
                          sha256=original['sha256'], replay=False, elapsed_seconds=original['elapsed_seconds'],
                          hostname=original['hostname'], alignment_rows=len(rows))
        if volume['prefix'] in replacements:
            path, replay, source = replacements[volume['prefix']]
            replacement_rows = source.read_bytes().splitlines(keepends=True)
            if len(replacement_rows) != replay['alignment_rows']:
                raise ValueError('Replay row count differs')
            require_preserved(Counter(rows), Counter(replacement_rows))
            rows = replacement_rows
            provenance.update(source=str(source), receipt=str(path), receipt_sha256=digest(path),
                              sha256=replay['output_sha256'], replay=True, extra_options=config['extra_options'],
                              elapsed_seconds=replay['elapsed_seconds'], hostname=replay['hostname'], alignment_rows=len(rows))
        for row in rows:
            fields = row.rstrip(b'\n').split(b'\t')
            qcov, scov, qfull, sfull = helper.validate_coverage(fields, columns)
            if float(fields[columns.index('evalue')]) > manifest['search_settings']['evalue']:
                raise ValueError('A replay hit exceeds the original E-value cutoff')
            qcoverage[qcov] += 1
            scoverage[scov] += 1
            full_q += qfull
            full_s += sfull
            full_both += qfull and sfull
        new_rows.extend(rows)
        selected.append(provenance)
    original_bytes = (run / 'diamond.tsv').read_bytes()
    if b''.join(old_source_rows) != original_bytes:
        raise ValueError('Original merge differs from the ordered original shards')
    require_preserved(Counter(old_source_rows), Counter(new_rows))
    merged = b''.join(new_rows)
    ids = sorted({row.split(b'\t')[1] for row in new_rows})
    timestamp = now()
    selection = dict(created=timestamp, original_manifest_sha256=digest(run / 'manifest.json'),
                     original_shards=len(selected)-len(replacements), replayed_shards=len(replacements), sources=selected)
    summary = dict(status='complete', shards=len(selected), alignment_rows=len(new_rows),
                   distinct_subjects=len(ids), sha256=hashlib.sha256(merged).hexdigest(), columns=columns,
                   coverage=dict(counting_unit='reported alignment/HSP; every retained row counted once',
                       query=helper.coverage_summary(qcoverage), subject=helper.coverage_summary(scoverage),
                       full_coordinate_coverage=dict(query_hsps=full_q, subject_hsps=full_s, both_hsps=full_both),
                       definition=old_summary['coverage']['definition']),
                   finished=timestamp, merge_revision=config['revision'],
                   original_alignment_rows=len(old_source_rows), added_alignment_rows=len(new_rows)-len(old_source_rows),
                   original_rows_preserved=True, replayed_shards=len(replacements),
                   original_settings_shards=len(selected)-len(replacements), replay_extra_options=config['extra_options'],
                   search_settings_scope='Mixed merge: explicit replay overrides plus unchanged original shards; see merge_selection.json.',
                   previous_results=str(backup), selection_manifest=str(run/'merge_selection.json'),
                   original_run_timing_summary=str(backup/'summary.json'),
                   total_selected_worker_seconds=sum(s['elapsed_seconds'] for s in selected))
    timing = 'task\tvolume\thost\tseconds\talignments\n' + ''.join(
        f"{s['task']}\t{s['volume']}\t{s['hostname']}\t{s['elapsed_seconds']:.3f}\t{s['alignment_rows']}\n" for s in selected)
    payloads = {'diamond.tsv':merged,
                'diamond.with_headers.tsv':('\t'.join(columns)+'\n').encode()+merged,
                'diamond.subject_ids.txt':b''.join(x+b'\n' for x in ids), 'timing.tsv':timing.encode(),
                'summary.json':(json.dumps(summary,indent=2)+'\n').encode(),
                'merge_selection.json':(json.dumps(selection,indent=2)+'\n').encode()}
    # Prepare all outputs and validate all inputs before changing the active result.
    for name, data in payloads.items():
        (run/(name+'.replay.partial')).write_bytes(data)
    backup.mkdir()
    backups = {}
    for name in list(payloads)+['manifest.json']:
        source = run/name
        if source.exists():
            shutil.copy2(source,backup/name)
            if digest(source) != digest(backup/name):
                raise ValueError('Backup verification failed')
            backups[name] = digest(source)
    (backup/'snapshot.json').write_text(json.dumps(dict(created=timestamp,sha256=backups),indent=2)+'\n')
    receipt = dict(status='publishing',revision=config['revision'],started=timestamp,backup=str(backup),
                   input_sha256=dict(config=digest(args.config),manifest=digest(run/'manifest.json'),
                                     coverage_module=digest(config['coverage_module'])),
                   script_sha256=digest(__file__), original_files_sha256=backups,
                   output_sha256={name:hashlib.sha256(data).hexdigest() for name,data in payloads.items()})
    receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
    for name in payloads:
        (run/(name+'.replay.partial')).replace(run/name)
    for name, expected in receipt['output_sha256'].items():
        if digest(run/name) != expected:
            raise ValueError('Published output checksum differs')
    receipt.update(status='complete',finished=now(),summary=summary)
    receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
