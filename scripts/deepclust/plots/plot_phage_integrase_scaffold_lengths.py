#!/usr/bin/env python3
"""Model-hit scaffold-length analysis, configured externally.

Reload an in-memory requested table with the selected model's MGnify proteins.
Count every distinct protein/scaffold link, not every distinct scaffold.
The on-disk SQLite database is opened read-only and is never modified.
"""
import argparse
from array import array
from collections import Counter
import csv
import datetime
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import time
from urllib.parse import quote

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np


def now():
    return datetime.datetime.now().astimezone().isoformat()


def lookup_lengths_two_stage(con, cfg, status, state):
    """Read indexed links, then each distinct scaffold once in primary-key order."""
    link_query = ('SELECT q.protein_id, l.contig_id '
                  'FROM requested AS q CROSS JOIN links AS l ON l.protein_id=q.protein_id')
    state['link_query'] = link_query
    state['link_query_plan'] = [list(r) for r in con.execute('EXPLAIN QUERY PLAN ' + link_query)]
    status('querying_links')
    found, weights = set(), Counter()
    proteins, contigs = array('Q'), array('Q')
    links = 0
    start = last = time.monotonic()
    for protein, contig in con.execute(link_query):
        found.add(protein)
        weights[contig] += 1
        proteins.append(protein)
        contigs.append(contig)
        links += 1
        if time.monotonic() - last >= cfg['progress_seconds']:
            status('querying_links', proteins_with_links=len(found), links_read=links,
                   distinct_contigs=len(weights), elapsed_seconds=time.monotonic() - start)
            last = time.monotonic()
    state['link_lookup_seconds'] = time.monotonic() - start
    distinct_contigs = len(weights)
    status('loading_contig_requests', proteins_with_links=len(found), links_read=links,
           distinct_contigs=distinct_contigs, elapsed_seconds=time.monotonic() - start)
    con.execute('DROP TABLE requested')
    con.execute('CREATE TEMP TABLE requested_contigs(contig_id INTEGER PRIMARY KEY, weight INTEGER NOT NULL)')
    con.executemany('INSERT INTO requested_contigs VALUES(?,?)',
                    ((contig, weights[contig]) for contig in sorted(weights)))
    con.commit()
    del weights
    query = ('SELECT q.contig_id, q.weight, s.contig_length '
             'FROM requested_contigs AS q LEFT JOIN scaffolds AS s ON s.contig_id=q.contig_id')
    state['scaffold_query'] = query
    state['scaffold_query_plan'] = [list(r) for r in con.execute('EXPLAIN QUERY PLAN ' + query)]
    status('querying_scaffold_lengths', contigs_read=0, distinct_contigs=distinct_contigs)
    lengths, invalid_contigs = Counter(), set()
    invalid = visited = weighted_links = 0
    scaffold_start = last = time.monotonic()
    for contig, weight, length in con.execute(query):
        visited += 1
        weighted_links += weight
        if isinstance(length, int) and length > 0:
            lengths[length] += weight
        else:
            invalid += weight
            invalid_contigs.add(contig)
        if time.monotonic() - last >= cfg['progress_seconds']:
            status('querying_scaffold_lengths', contigs_read=visited,
                   distinct_contigs=distinct_contigs, weighted_links_read=weighted_links,
                   elapsed_seconds=time.monotonic() - start)
            last = time.monotonic()
    assert visited == distinct_contigs and weighted_links == links
    valid = (found if not invalid_contigs else
             {protein for protein, contig in zip(proteins, contigs) if contig not in invalid_contigs})
    state.update(scaffold_lookup_seconds=time.monotonic() - scaffold_start,
                 distinct_contigs=distinct_contigs, contigs_read=visited,
                 weighted_links_read=weighted_links)
    return lengths, found, valid, invalid, links, start


def run(cfg):
    receipt = Path(cfg['receipt'])
    if Path(cfg['length_counts']).exists():
        raise RuntimeError('Saved length counts already exist. Use those for plotting; do not repeat the database query.')
    state = {'started': now(), 'config': cfg,
             'counting_unit': 'One count per selected protein–contig link; shared contigs counted once for each linked protein'}

    def status(stage, **extra):
        state.update(stage=stage, updated=now(), **extra)
        tmp = receipt.with_suffix('.json.partial')
        tmp.write_text(json.dumps(state, indent=2) + '\n')
        tmp.replace(receipt)
        print(json.dumps({'stage': stage, **extra}), flush=True)

    try:
        if cfg.get('selection_receipt'):
            status('loading_selected_hits')
            selection = json.loads(Path(cfg['selection_receipt']).read_text())
            assert selection['status'] == 'complete' and selection['model'] == cfg['model']
            src = Path(cfg['hits']).stat()
            assert (src.st_size, src.st_mtime_ns) == (selection['input_bytes'], selection['input_mtime_ns'])
            assert hashlib.sha256(Path(cfg['selected_proteins']).read_bytes()).hexdigest() == selection['selected_sha256']
            ids = {}
            with gzip.open(cfg['selected_proteins'], 'rt') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    protein = int(row['protein_id'])
                    assert protein not in ids
                    ids[protein] = row['protein_accession']
            assert len(ids) == selection['selected_proteins'] and ids
            hit_rows = selection['selected_hit_rows']
            accessions = set(selection['model_accessions'])
            hits_sha256 = selection['hits_sha256']
            summary = json.loads(Path(cfg['hits_summary']).read_text())
            assert summary['status'] == 'complete' and summary['outputs']['hits']['sha256'] == hits_sha256
        else:
            status('selecting_hits')
            ids = {}
            hit_rows = total_rows = 0
            accessions = set()
            digest = hashlib.sha256()
            with Path(cfg['hits']).open('rb') as raw:
                def lines():
                    for line in raw:
                        digest.update(line)
                        yield line.decode('utf-8')
                for row in csv.DictReader(lines(), delimiter='\t'):
                    total_rows += 1
                    if row['model'] != cfg['model']:
                        continue
                    match = re.fullmatch(cfg['protein_pattern'], row['target'])
                    if match:
                        protein = int(match.group(1))
                        if protein in ids and ids[protein] != row['target']:
                            raise ValueError('Distinct accessions collapse to one numeric protein ID')
                        ids[protein] = row['target']
                        accessions.add(row['model_accession'])
                        hit_rows += 1
            summary = json.loads(Path(cfg['hits_summary']).read_text())
            assert summary['status'] == 'complete'
            assert total_rows == summary['outputs']['hits']['rows']
            assert digest.hexdigest() == summary['outputs']['hits']['sha256']
            assert ids, 'No selected MGnify proteins'
            with gzip.open(cfg['selected_proteins'], 'wt') as f:
                f.write('protein_accession\tprotein_id\n')
                for protein, accession in sorted(ids.items()):
                    f.write(f'{accession}\t{protein}\n')
            hits_sha256 = digest.hexdigest()
        db = Path(cfg['sqlite']).resolve()
        if db.is_relative_to(Path('/tmp')) or db.is_relative_to(Path('/var/tmp')):
            raise ValueError('The SQLite database must use persistent storage, not temporary storage')
        before = db.stat()
        move = json.loads(Path(cfg['move_receipt']).read_text())
        assert move['stage'] == 'moved_to_VAST' and move['copy_size_verified']
        assert before.st_size == move['destination_bytes']
        state.update(hits_sha256=hits_sha256, selected_hit_rows=hit_rows,
                     selected_proteins=len(ids), model_accessions=sorted(accessions),
                     input_threshold=summary['threshold'], sqlite_bytes=before.st_size,
                     sqlite_mtime_ns=before.st_mtime_ns,
                     sqlite_validation='Copy size verified; full integrity check pending; no database checksum requested')
        con = sqlite3.connect('file:' + quote(str(db), safe='/') + '?mode=ro&immutable=1', uri=True)
        con.execute('PRAGMA temp_store=MEMORY')
        con.execute('PRAGMA cache_size=-' + str(cfg['sqlite_cache_kib']))
        # A new connection has no benchmark table; explicitly reload every selected ID.
        con.execute('CREATE TEMP TABLE requested(protein_id INTEGER PRIMARY KEY)')
        con.executemany('INSERT INTO requested VALUES(?)', ((p,) for p in ids))
        con.commit()
        assert con.execute('SELECT COUNT(*) FROM requested').fetchone()[0] == len(ids)
        if cfg.get('lookup_strategy') == 'two_stage':
            lengths, found, valid, invalid, links, start = lookup_lengths_two_stage(con, cfg, status, state)
        else:
            query = ('SELECT q.protein_id, l.contig_id, s.contig_length '
                     'FROM requested AS q CROSS JOIN links AS l ON l.protein_id=q.protein_id '
                     'LEFT JOIN scaffolds AS s ON s.contig_id=l.contig_id')
            state['query'] = query
            state['query_plan'] = [list(r) for r in con.execute('EXPLAIN QUERY PLAN ' + query)]
            status('querying_sqlite', requested_table_rows=len(ids))
            lengths = Counter()
            found, valid = set(), set()
            invalid = links = 0
            start = last = time.monotonic()
            for protein, contig, length in con.execute(query):
                found.add(protein)
                links += 1
                if isinstance(length, int) and length > 0:
                    lengths[length] += 1
                    valid.add(protein)
                else:
                    invalid += 1
                if time.monotonic() - last >= cfg['progress_seconds']:
                    status('querying_sqlite', proteins_with_links=len(found),
                           links_read=links, elapsed_seconds=time.monotonic() - start)
                    last = time.monotonic()
        con.close()
        assert (db.stat().st_size, db.stat().st_mtime_ns) == (before.st_size, before.st_mtime_ns)
        assert sum(lengths.values()) + invalid == links
        assert lengths, 'No positive scaffold lengths were retrieved'
        with gzip.open(cfg['unresolved_proteins'], 'wt') as f:
            f.write('protein_accession\treason\n')
            for protein in sorted(ids.keys() - valid):
                reason = 'no_link_in_selected_release' if protein not in found else 'no_positive_scaffold_length'
                f.write(f'{ids[protein]}\t{reason}\n')
        with gzip.open(cfg['length_counts'], 'wt') as f:
            f.write('scaffold_length_bp\tprotein_scaffold_links\n')
            for length, count in sorted(lengths.items()):
                f.write(f'{length}\t{count}\n')
        status('plotting', lookup_seconds=time.monotonic() - start,
               links_read=links, elapsed_seconds=time.monotonic() - start,
               proteins_with_links=len(found), proteins_with_valid_lengths=len(valid),
               proteins_without_links=len(ids.keys() - found),
               proteins_without_valid_lengths=len(ids.keys() - valid),
               total_links=links, invalid_length_links=invalid, plotted_links=sum(lengths.values()))
        values = np.array(sorted(lengths), dtype=np.int64)
        weights = np.array([lengths[int(v)] for v in values], dtype=np.int64)
        cumulative = np.cumsum(weights)
        n = int(cumulative[-1])

        def percentile(q):
            rank = (n - 1) * q / 100
            lo, hi = int(np.floor(rank)), int(np.ceil(rank))
            a = int(values[np.searchsorted(cumulative, lo, side='right')])
            b = int(values[np.searchsorted(cumulative, hi, side='right')])
            return a + (b - a) * (rank - lo)

        low, high = int(values[0]), int(values[-1])
        upper = high if high > low else low + 1
        edges = np.geomspace(low, upper, cfg['histogram_bins'] + 1)
        edges[0], edges[-1] = low, upper
        counts, edges = np.histogram(values, bins=edges, weights=weights)
        assert int(counts.sum()) == n
        stats = dict(minimum_bp=low, maximum_bp=high,
                     mean_bp=float(np.average(values, weights=weights)),
                     percentiles_bp={str(q): percentile(q) for q in cfg['percentiles']})
        fig, ax = plt.subplots(figsize=cfg['figure_inches'])
        ax.bar(edges[:-1], counts, width=np.diff(edges), align='edge',
               color=cfg['color'], edgecolor='white', linewidth=.35)
        ax.set(xscale='log', yscale='log', xlim=(edges[0], edges[-1]), ylim=(.8, max(counts) * 1.5),
               xlabel='Full scaffold length (bp; log scale)',
               ylabel='Protein–scaffold links per length bin (log scale)')
        ax.xaxis.set_major_locator(LogLocator(base=10))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:,.0f}'))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:,.0f}'))
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#e0e5eb', linewidth=.7)
        fig.suptitle(cfg['title'], fontsize=15, fontweight='bold', y=.97)
        fig.text(.5, .91, f'{len(valid):,} of {len(ids):,} selected proteins mapped  |  {n:,} protein–scaffold links',
                 ha='center', fontsize=11)
        fig.text(.5, .87, f'Median: {percentile(50):,.0f} bp  |  99th percentile: {percentile(99):,.0f} bp',
                 ha='center', fontsize=10, color='#444444')
        fig.text(.5, .027,
                 f"MGnify {cfg['metadata_release']} metadata; {cfg.get('protein_scope', 'representative hits')} passing model-specific GA thresholds.\n"
                 f"Shared scaffolds count once per matching protein. {cfg['histogram_bins']} equal-width log-length bins.\n"
                 'Lengths describe full scaffolds; this plot does not establish nucleotide-download completion.',
                 ha='center', fontsize=9, color='#444444')
        fig.tight_layout(rect=(0, .12, 1, .84))
        fig.savefig(cfg['output_png'], dpi=cfg['dpi'], facecolor='white')
        plt.close(fig)
        status('complete', stats=stats, histogram_counts=counts.tolist(),
               histogram_edges_bp=edges.tolist(),
               png_sha256=hashlib.sha256(Path(cfg['output_png']).read_bytes()).hexdigest())
    except BaseException as e:
        status('failed', error=repr(e))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    run(json.loads(parser.parse_args().config.read_text()))
