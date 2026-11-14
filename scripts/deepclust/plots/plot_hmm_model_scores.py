#!/usr/bin/env python3
"""Plot per-model sequence bit scores from live hmmscan or validated merged hits."""

if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import argparse
import collections
import csv
import datetime
import glob
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def source_label(protein):
    """Apply the accession-label rules used by count_deepclust_sources.py."""
    if '_JGI_' in protein:
        return 'IMG'
    if protein.startswith('MGV-GENOME-'):
        return 'MGV'
    if re.match(r'^NOV[^_]*_', protein):
        return 'NovelFams'
    return protein.split('_', 1)[0]


def run_tables(config):
    """Choose one coherent result per shard, never original plus resumed copies."""
    from scripts.deepclust.hmm.report_hmm_progress import choose_tables
    run = Path(config['run'])
    checkpoint_root = Path(config['checkpoint_root']) if config.get('checkpoint_root') else None
    manifest = run / 'manifest.json'
    count = len(json.loads(manifest.read_text())['volumes'])
    if count != config['expected_shards']:
        raise ValueError('Unexpected shard count')
    if sha(run / 'model.hmm') != sha(config['model_library']):
        raise ValueError('Plot model library differs from run')
    manifest_sha = sha(manifest)
    selected = []
    for task in range(1, count+1):
        base = f'shard_{task:03d}'
        paths, kind = choose_tables(run, base, checkpoint_root)
        checkpoint = None
        if kind == 'continuation':
            checkpoint = json.loads((checkpoint_root/base/'checkpoint.json').read_text())
            if checkpoint['manifest_sha256'] != manifest_sha or checkpoint['task'] != task:
                raise ValueError('Checkpoint belongs to a different run/shard')
        for i, path in enumerate(paths):
            info = dict(shard=task, attempt=kind)
            if checkpoint and i == 0:
                info['expected_prefix_sha256'] = checkpoint['tables']['hits']['repaired_prefix_sha256']
            selected.append((path, info))
    return selected


def collect(config):
    models = {}
    for block in Path(config['model_library']).read_text().split('//'):
        fields = {line.split()[0]: line.split()[1:] for line in block.splitlines() if line.strip()}
        if 'NAME' in fields:
            name = fields['NAME'][0]
            if name in models:
                raise ValueError('Duplicate model: ' + name)
            models[name] = {'accession': fields.get('ACC', ['-'])[0],
                            'ga_sequence': float(fields['GA'][0].rstrip(';'))}
    scores = collections.defaultdict(list)
    database_scores = collections.defaultdict(lambda: collections.defaultdict(list))
    database_hits = collections.Counter()
    database_proteins = collections.defaultdict(set)

    def add(protein, model, score):
        scores[model].append(float(score))
        source = source_label(protein)
        database_scores[model][source].append(float(score))
        database_hits[source] += 1
        database_proteins[source].add(protein)

    sources = []
    receipt = None
    if config['input_format'] == 'merged':
        receipt = json.loads(Path(config['completion_receipt']).read_text())
        path = Path(config['input'])
        if receipt['status'] != 'complete' or sha(path) != receipt['outputs']['hits']['sha256']:
            raise ValueError('Merged hits are not validated by completion receipt')
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                add(row['target'], row['model'], row['sequence_score'])
        if sum(map(len, scores.values())) != receipt['outputs']['hits']['rows']:
            raise ValueError('Merged row count mismatch')
        sources.append({'path': str(path), 'sha256': sha(path), 'bytes': path.stat().st_size})
    elif config['input_format'] in ('hmmscan', 'hmmscan_run'):
        if config['input_format'] == 'hmmscan_run':
            selected = run_tables(config)
        else:
            patterns = config['input'] if isinstance(config['input'], list) else [config['input']]
            candidates = sorted({Path(p) for pattern in patterns for p in glob.glob(pattern)})
            tables = {}
            for path in candidates:
                key = path.parent / path.name.removesuffix('.partial').removesuffix('.hmmscan.tbl')
                if key not in tables or path.name.endswith('.hmmscan.tbl'):
                    tables[key] = path
            paths = sorted(tables.values())
            if len(paths) != config['expected_input_files']:
                raise ValueError('Unexpected number of input tables')
            selected = [(p, {}) for p in paths]
        prefix_proteins = {}
        # Freeze each read at its initial byte length; discard only an unfinished last line.
        for path, info in selected:
            try:
                handle = path.open('rb')
            except FileNotFoundError:
                # A worker may finish and rename its table during collection.
                if path.suffix != '.partial':
                    raise
                path = path.with_suffix('.hmmscan.tbl')
                handle = path.open('rb')
            with handle:
                data = handle.read(os.fstat(handle.fileno()).st_size)
            end = data.rfind(b'\n') + 1
            complete = data[:end]
            if 'expected_prefix_sha256' in info:
                if hashlib.sha256(data).hexdigest() != info['expected_prefix_sha256'] or end != len(data):
                    raise ValueError('Repaired prefix checksum/completeness mismatch')
                prefix_proteins[info['shard']] = set()
            sources.append({'path': str(path), 'bytes_read': len(data), 'complete_bytes': end,
                            'complete_prefix_sha256': hashlib.sha256(complete).hexdigest(), **info})
            for line in complete.decode().splitlines():
                if not line.strip() or line.startswith('#'):
                    continue
                row = line.split(maxsplit=18)
                if len(row) < 18:
                    raise ValueError('Malformed complete HMMER row')
                if 'expected_prefix_sha256' in info:
                    prefix_proteins[info['shard']].add(row[2])
                elif info.get('attempt') == 'continuation' and row[2] in prefix_proteins.get(info['shard'], set()):
                    raise ValueError('Protein occurs in both checkpoint prefix and suffix')
                add(row[2], row[0], row[5])
    else:
        raise ValueError('Unsupported input format')
    if set(scores) - set(models):
        raise ValueError('Hits contain unknown models')
    panels = []
    for name in sorted(models):
        values = np.asarray(scores[name], dtype=float)
        if not np.isfinite(values).all():
            raise ValueError('Non-finite score')
        counts, edges = np.histogram(values, bins=config['bins'])
        assert int(counts.sum()) == len(values)
        by_database = {source: np.histogram(local, bins=edges)[0].tolist()
                       for source, local in sorted(database_scores[name].items())}
        stacked = np.zeros(len(counts), dtype=np.int64)
        for local in by_database.values():
            stacked += np.asarray(local, dtype=np.int64)
        if not np.array_equal(stacked, counts):
            raise ValueError('Database stacks do not conserve histogram counts')
        panels.append(dict(model=name, **models[name], count=len(values),
                           median=float(np.median(values)) if len(values) else None,
                           counts=counts.tolist(), edges=edges.tolist(), database_counts=by_database))
    return dict(status='final' if receipt else 'partial',
                captured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                metric='Full-sequence bit score; one reported protein-model row',
                selection='Model-specific sequence/domain GA thresholds; reported hits only',
                total_rows=sum(p['count'] for p in panels), panels=panels, sources=sources,
                unique_protein_ids=sum(len(ids) for ids in database_proteins.values()),
                database_distribution=[dict(source=k, hit_rows=database_hits[k],
                                            unique_protein_ids=len(database_proteins[k]))
                                       for k in sorted(database_hits)],
                database_classification='DeepClust retained accession labels: _JGI_ => IMG; MGV-GENOME- => MGV; NOV-prefix => NovelFams; otherwise first underscore-delimited prefix. No sequence deduplication or IMG/VR membership inference.',
                model_library_sha256=sha(config['model_library']),
                completion_receipt_sha256=sha(config['completion_receipt']) if receipt else None)


def plot(config, snapshot):
    if config['panel_order'] == 'hits_desc':
        panels = sorted(snapshot['panels'], key=lambda p: (-p['count'], p['model']))
        order_label = 'Panels ordered by decreasing hit count'
    elif config['panel_order'] == 'model':
        panels = sorted(snapshot['panels'], key=lambda p: p['model'])
        order_label = 'Panels ordered by model name'
    else:
        raise ValueError('Unknown panel_order')
    snapshot['panels'] = panels
    database_order = [r['source'] for r in sorted(snapshot['database_distribution'],
                      key=lambda r: (-r['hit_rows'], r['source']))]
    colors = config['database_colors']
    if set(database_order) - set(colors):
        raise ValueError('Configure colors for sources: '+str(sorted(set(database_order)-set(colors))))
    snapshot['histogram_database_order'] = database_order
    snapshot['histogram_database_colors'] = {s: colors[s] for s in database_order}
    cols = config['columns']; rows = math.ceil(len(panels) / cols)
    fig = plt.figure(figsize=(cols * 4, rows * 3 + 2.3))
    grid = fig.add_gridspec(rows+2, cols, height_ratios=[1.65,.65]+[3]*rows)
    header = fig.add_subplot(grid[0,:]); header.axis('off')
    legend_ax = fig.add_subplot(grid[1,:]); legend_ax.axis('off')
    axes = np.asarray([[fig.add_subplot(grid[r+2,c]) for c in range(cols)] for r in range(rows)])
    panel_text = []
    for ax, panel in zip(axes.flat, panels):
        edges = np.asarray(panel['edges'])
        bottom = np.zeros(len(panel['counts']), dtype=np.int64)
        for source in database_order:
            counts = np.asarray(panel['database_counts'].get(source, np.zeros(len(bottom))), dtype=np.int64)
            if counts.any():
                nonzero = counts > 0
                ax.bar(edges[:-1][nonzero], counts[nonzero], bottom=bottom[nonzero], width=np.diff(edges)[nonzero], align='edge',
                       color=colors[source], linewidth=0)
            bottom += counts
        ax.axvline(panel['ga_sequence'], color='#cc552b', linestyle='--', linewidth=1.2)
        title = ax.set_title(panel['model'], fontsize=11, fontweight='bold', loc='left', pad=25)
        median = 'NA' if panel['median'] is None else f"{panel['median']:.1f}"
        stats = ax.text(0, 1.015, f"n = {panel['count']:,}  |  median = {median}  |  GA = {panel['ga_sequence']:g}",
                        transform=ax.transAxes, ha='left', va='bottom', fontsize=8)
        panel_text.append((ax,title,stats))
        ax.tick_params(labelsize=8); ax.set_xlabel('Sequence bit score', fontsize=8)
        ax.set_ylabel('Hit rows', fontsize=8); ax.grid(axis='y', alpha=.16)
        ax.set_axisbelow(True); ax.spines[['top', 'right']].set_visible(False)
    for ax in list(axes.flat)[len(panels):]:
        ax.set_visible(False)
    label = 'FINAL — validated merged results' if snapshot['status'] == 'final' else 'IN PROGRESS — partial output snapshot'
    heading = header.text(.5,.5,f"{config['title']}\n{label}\n"
                 f"{len(panels)} models | {snapshot['total_rows']:,} protein–model hit rows | {snapshot['captured_utc'][:19]} UTC\n"
                 f"{order_label}; independent linear axes.\n"
                 f"{config['bins']} bins per model; stacked by source database; dashed orange = sequence GA cutoff.",
                 fontsize=16, ha='center', va='center')
    legend = legend_ax.legend(handles=[Patch(facecolor=colors[s], label=config['database_labels'].get(s,s)) for s in database_order],
                             loc='center', ncol=6, frameon=False, fontsize=12)
    fig.tight_layout(h_pad=1.8, w_pad=1.3)
    fig.canvas.draw(); renderer = fig.canvas.get_renderer()
    if heading.get_window_extent(renderer).overlaps(legend.get_window_extent(renderer)):
        raise ValueError('Title and database legend overlap')
    for ax,title,stats in panel_text:
        if title.get_window_extent(renderer).overlaps(stats.get_window_extent(renderer)) or stats.get_window_extent(renderer).overlaps(ax.get_window_extent(renderer)):
            raise ValueError('Model statistics overlap title or plotting area')
    snapshot['layout_validation'] = dict(title_legend_overlap=False, panel_text_plot_overlap=False, checked_models=len(panel_text))
    output = Path(config['output']); output.parent.mkdir(parents=True, exist_ok=True)
    temp = output.with_suffix('.partial.png'); fig.savefig(temp, dpi=config['dpi']); plt.close(fig)
    temp.replace(output)
    snapshot['output'] = str(output); snapshot['png_sha256'] = sha(output)


def plot_databases(config, snapshot):
    rows = sorted(snapshot['database_distribution'],
                  key=lambda r: (-r['unique_protein_ids'], r['source']))
    labels = [config['database_labels'].get(r['source'], r['source']) for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(16, max(7, len(rows) * .52)), sharey=True)
    for ax, key, total, color, title in [
            (axes[0], 'unique_protein_ids', snapshot['unique_protein_ids'], '#287f8e', 'Unique protein IDs with a hit'),
            (axes[1], 'hit_rows', snapshot['total_rows'], '#b96b35', 'Protein–model hit rows')]:
        values = [r[key] for r in rows]
        bars = ax.barh(range(len(rows)), values, color=color, height=.65)
        ax.set_yticks(range(len(rows)), labels)
        ax.set_xlim(0, max(values, default=1) * 1.4)
        ax.bar_label(bars, labels=[f'{v:,} ({100*v/total:.2f}%)' if total else '0' for v in values],
                     padding=5, fontsize=9)
        ax.set_title(title, fontsize=13, pad=12)
        ax.set_xlabel('Count (linear scale)'); ax.grid(axis='x', alpha=.15)
        ax.set_axisbelow(True); ax.spines[['top', 'right']].set_visible(False)
        ax.ticklabel_format(axis='x', style='plain'); ax.tick_params(axis='y', length=0)
    axes[0].invert_yaxis()
    state = 'FINAL — validated merged results' if snapshot['status'] == 'final' else 'IN PROGRESS — partial output snapshot'
    fig.suptitle(f"{config['database_title']}\n{state}\n"
                 f"{snapshot['unique_protein_ids']:,} unique protein IDs | {snapshot['total_rows']:,} hit rows | {snapshot['captured_utc'][:19]} UTC", fontsize=15)
    fig.text(.5, .025, 'Representative proteins with reported HMM hits only. One protein can match several models.\n'
             'Sources are retained accession labels, not all biological origins; IMG/VR membership is not separated from IMG.\n'
             'Sorted by unique protein count. Counts are not deduplicated by amino-acid sequence.', ha='center', fontsize=10)
    fig.tight_layout(rect=(0, .11, 1, .86), w_pad=3)
    output = Path(config['database_output']); output.parent.mkdir(parents=True, exist_ok=True)
    temp = output.with_suffix('.partial.png'); fig.savefig(temp, dpi=config['dpi']); plt.close(fig)
    temp.replace(output)
    snapshot['database_output'] = str(output); snapshot['database_png_sha256'] = sha(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--wait', action='store_true', help='Wait for configured merged completion receipt')
    args = parser.parse_args(); config = json.loads(Path(args.config).read_text())
    if args.wait:
        if config['input_format'] != 'merged':
            raise ValueError('Waiting requires merged input')
        while not Path(config['completion_receipt']).exists():
            time.sleep(config['poll_seconds'])
    snapshot = collect(config); plot(config, snapshot)
    if 'database_output' in config:
        plot_databases(config, snapshot)
    snapshot['configuration'] = config; snapshot['script_sha256'] = sha(__file__)
    # Update only this record, preserving compact formatting in the large evidence file.
    path = Path(config['evidence']); text = path.read_text(); key = config['evidence_key']
    marker = '    ' + json.dumps(key) + ': '
    encoded = json.dumps(snapshot, indent=2).replace('\n', '\n    ')
    if marker in text:
        start = text.index(marker) + len(marker)
        _, size = json.JSONDecoder().raw_decode(text[start:])
        text = text[:start] + encoded + text[start + size:]
    else:
        start = text.index('  "records": {') + len('  "records": {')
        text = text[:start] + '\n' + marker + encoded + ',' + text[start:]
    json.loads(text)
    temp = path.with_suffix('.partial.json'); temp.write_text(text); temp.replace(path)
    print(json.dumps({k: snapshot[k] for k in ['status', 'captured_utc', 'total_rows', 'output', 'png_sha256']}), flush=True)


if __name__ == '__main__':
    main()
