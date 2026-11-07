#!/usr/bin/env python3
"""Wait for a complete DeepClust source census and add validated counts to a PDF."""
import argparse
import csv
import datetime
import json
from pathlib import Path
import re
import sqlite3
import subprocess
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('scan-output', 'base-report', 'output-markdown', 'output-pdf', 'renderer', 'python', 'font-dir'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--poll-seconds', type=float, required=True)
    a = p.parse_args()
    if a.poll_seconds <= 0:
        p.error('poll interval must be positive')
    while True:
        receipt = a.scan_output / 'status.json'
        if receipt.exists():
            status = json.loads(receipt.read_text())
            if status['status'] == 'complete':
                break
            if status['status'] == 'interrupted':
                raise RuntimeError('Source scan was interrupted; resume it before generating final statistics')
        time.sleep(a.poll_seconds)
    db = sqlite3.connect((a.scan_output / 'source_counts.sqlite').resolve().as_uri() + '?mode=ro', uri=True)
    counts = db.execute('SELECT label,protein_rows FROM projects ORDER BY protein_rows DESC').fetchall()
    rows = db.execute('SELECT SUM(rows) FROM chunks').fetchone()[0]
    assert rows == status['input']['rows'] == status['rows_scanned']
    assert sum(count for _, count in counts) == rows
    aliases = {'Mgnify': 'MGnify', 'metaclust': 'Metaclust'}
    table = ['| Database / source label | Protein identifier rows | Share |', '|---|---:|---:|']
    for label, count in counts:
        table.append(f'| {aliases.get(label, label)} | {count:,} | {100*count/rows:.4f}% |')
    table.append(f'| **Total** | **{rows:,}** | **100%** |')
    date = datetime.datetime.now().astimezone().strftime('%Y-%m-%d %H:%M %Z')
    section = '\n\n# Complete installed DeepClust database: measured source counts\n\n'
    section += f'Census completed {date}. Every row of the installed full protein Parquet was scanned, reading the f0 accession column: {rows:,} rows across {status["input"]["rowgroups"]:,} row groups. This is the full installed database, independent of any BLAST query.\n\n'
    section += '\n'.join(table) + '\n\n'
    section += ('These are counts of retained protein identifier rows by their source labels after DeepClust preprocessing. They are not the original publication input counts, unique amino-acid sequence counts, genome counts, or an overlap-aware census of every source that may contain a sequence. IMG provenance prefixes are grouped under IMG; all NOV-prefixed identifiers are grouped under NovelFams, and MGV-GENOME identifiers under MGV. Other source prefixes remain visible with their observed labels. No row is silently discarded. The per-source totals sum exactly to the full Parquet row count.\n\n'
                'The remaining sections preserve the earlier project report and its explicitly dated retrieval snapshots; those numbers are historical.\n\n')
    if not any('smag' in label.lower() for label, _ in counts):
        section += ('SMAGs was listed among the original published input sources, but no separately labeled SMAGs prefix was found in the installed accession column. This establishes absence of that retained label, not absence of SMAGs-derived sequences or Tara-derived proteins. Source labels may be lost when identical inputs are deduplicated.\n\n')
    text = a.base_report.read_text()
    old_topaz = ('Two requested proteins. The existing wrapper accepts a supplied original assembly FASTA or explicit mapping. A verified general release inventory, shared cache and bulk source discovery have not been completed. This is an investigation/implementation gap. We have not established that TOPAZ lacks nucleotide contigs or that it was constructed like SRC/MERC.')
    new_topaz = ('Update 2026-11-07: both requested TOPAZ proteins were resolved through the original public OSF data. Exact gene IDs occur in the original annotation of TOPAZ_IOD3_E010, and both amino-acid sequences match the source FAA records. The corresponding full contigs are 7,854 nt and 3,688 nt. Original FNA/FAA files, annotations, identifiers and validation receipts are cached in TOPAZ_cache. Public access and these two exact mappings are verified; a general resolver for arbitrary future TOPAZ accessions remains to be implemented.')
    text = text.replace(old_topaz, new_topaz)
    old_novel = ('Two and one requested proteins respectively. Current adapters expect explicit source-genome/protein/contig mappings. NOVH3AHU investigation points to UHGG/GMGB source metadata; NOV2M07A to GEM. Matching releases and identifier relationships need verification. No complete source mapping cache or automatic resolver has been built. Genome identity alone is insufficient to select a contig. These are unresolved provenance questions, not demonstrated nucleotide absence.')
    new_novel = ('Update 2026-11-07: one of two NOVH3AHU proteins is resolved. The original UHGG v1.0 embedded GFF maps GUT_GENOME254156_00140 to GUT_GENOME254156_1, a full 153,351-nt contig, and its annotated CDS translates exactly to the input protein. The other hit belongs to GMGB genome GMBC10.039_862; its full genome and exact protein are accessible, but a verified parent-contig identifier is still missing. The NovelFams context API returns coordinates but omits contig names. NOV2M07A has one requested protein, whose GEM source mapping remains unresolved. These are provenance gaps, not demonstrated nucleotide absence.')
    text = text.replace(old_novel, new_novel)
    text = re.sub(r'^date: ".*"$', f'date: "Revision 6 | {date}"', text, count=1, flags=re.M)
    boundary = text.index('---', 3) + 3
    text = text[:boundary] + section + text[boundary:]
    a.output_markdown.write_text(text)
    stats = a.output_markdown.with_name('deepclust_all_source_counts_20261107.tsv')
    with stats.open('w') as f:
        w = csv.writer(f, delimiter='\t'); w.writerow(['database', 'protein_identifier_rows', 'fraction'])
        w.writerows((aliases.get(label, label), count, count/rows) for label, count in counts)
    subprocess.run([str(a.python), str(a.renderer), '--input', str(a.output_markdown), '--output', str(a.output_pdf), '--font-dir', str(a.font_dir)], check=True)
    result = dict(status='complete', created=date, rows=rows, sources=len(counts), counts=dict(counts), pdf=str(a.output_pdf), tsv=str(stats), pdf_bytes=a.output_pdf.stat().st_size)
    a.output_pdf.with_suffix('.validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
