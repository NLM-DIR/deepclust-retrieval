#!/usr/bin/env python3
"""Add requested STAT-search proteins to the existing S_EVE/I_EVE tree."""
import argparse
import csv
import glob
import json
import re
import shutil
import subprocess
import textwrap
import time
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def run(command, log):
    print('command=' + json.dumps(command), flush=True)
    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    with open(args.config) as handle:
        cfg = json.load(handle)
    with open(cfg['protein_metadata'], newline='') as handle:
        metadata = {row['protein_id']: row for row in csv.DictReader(handle, delimiter='\t')}
    if not Path(cfg['search_summary']).exists():
        raise RuntimeError('The distance-limited search has not finished')
    stage = Path(cfg['output']); stage.mkdir()
    work = Path(cfg['work']); work.mkdir()
    started = time.monotonic()
    base = list(SeqIO.parse(cfg['base_alignment'], 'fasta'))
    master = next(record for record in base if 'role=query' in record.description.split())
    proteins = []
    for pattern in cfg['protein_globs']:
        for filename in sorted(glob.glob(pattern)):
            proteins.extend(SeqIO.parse(filename, 'fasta'))
    if not proteins:
        raise RuntimeError('No STAT-search proteins were found')
    print(f'base_rows={len(base)} requested_new_proteins={len(proteins)}', flush=True)
    targets = {r.id for r in proteins}
    if len(targets) != len(proteins):
        raise RuntimeError('New protein identifiers repeat; cannot add all rows unambiguously')
    old_ids = {r.id for r in base}
    if old_ids & targets:
        raise RuntimeError('A new protein identifier already exists in the base alignment')
    SeqIO.write([SeqRecord(master.seq, id=master.id, description='')], work/'master.faa', 'fasta')
    SeqIO.write([SeqRecord(r.seq, id=r.id, description='') for r in proteins], work/'targets.faa', 'fasta')
    mm = cfg['mmseqs']; threads = str(cfg['threads'])
    querydb = work/'queryDB'; targetdb = work/'targetDB'; resultdb = work/'alnDB'; msadb = work/'msaDB'
    commands = [
        [mm, 'createdb', str(work/'master.faa'), str(querydb)],
        [mm, 'createdb', str(work/'targets.faa'), str(targetdb)],
        [mm, 'search', str(querydb), str(targetdb), str(resultdb), str(work/'mmseqs_work'),
         '-e', str(cfg['alignment_evalue']), '--max-seqs', str(len(proteins)), '--prefilter-mode', '2', '-a', '1', '--threads', threads],
        [mm, 'result2msa', str(querydb), str(targetdb), str(resultdb), str(msadb), '--msa-format-mode', '5', '--filter-msa', '0', '--threads', threads],
        [mm, 'unpackdb', str(msadb), str(work/'a3m_out'), '--unpack-name-mode', '0', '--unpack-suffix', '.a3m'],
    ]
    with (stage/'mmseqs.log').open('x') as log:
        for command in commands:
            run(command, log)
    aligned = list(SeqIO.parse(work/'a3m_out'/'0.a3m', 'fasta'))
    new_aligned = [record for record in aligned if record.id in targets]
    missing = targets - {record.id for record in new_aligned}
    if missing:
        (stage/'unaligned_proteins.txt').write_text('\n'.join(sorted(missing))+'\n')
        raise RuntimeError(f'MMseqs did not align {len(missing)} requested proteins; see unaligned_proteins.txt')
    print(f'aligned_new_proteins={len(new_aligned)}', flush=True)
    retained = []
    with (stage/'motif_decisions.tsv').open('x', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['protein_id', 'aligned_positions_116_119', 'motif_pass', 'retained'])
        for record in new_aligned:
            projected = ''.join(c for c in str(record.seq) if not c.islower())
            motif = projected[115:119]
            keep = re.fullmatch(r'[^-]D[DN][^-]', motif) is not None
            writer.writerow([record.id, motif, int(keep), int(keep)])
            if keep:
                retained.append(record)
    new_aligned = retained
    targets = {record.id for record in new_aligned}
    if not targets:
        raise RuntimeError('No new proteins pass the required S_EVE motif')
    SeqIO.write([record for record in proteins if record.id in targets], stage/'stat_new_proteins.faa', 'fasta')
    print(f'motif_retained={len(new_aligned)} motif_excluded={len(proteins)-len(new_aligned)}', flush=True)
    with (stage/'query_anchored.a3m').open('x') as alignment, (work/'fasttree_input.faa').open('x') as treein:
        for record in base + new_aligned:
            sequence = str(record.seq)
            label = record.id + ' source=LOGAN_STAT NEW=1' if record.id in targets else record.description
            alignment.write('>'+label+'\n'+sequence+'\n')
            treein.write('>'+record.id+'\n'+''.join(c for c in sequence if not c.islower())+'\n')
    with (stage/'query_anchored.tree.nwk').open('x') as out, (stage/'tree.log').open('x') as log:
        command = [cfg['fasttree'], '-nopr', '-seed', str(cfg['seed']), str(work/'fasttree_input.faa')]
        print('command='+json.dumps(command), flush=True)
        subprocess.run(command, stdout=out, stderr=log, check=True)
    print('tree_inferred', flush=True)
    diamond = cfg['diamond']; scoredb = work/'score_db'
    with (stage/'diamond.log').open('x') as log:
        run([diamond, 'makedb', '--in', str(work/'targets.faa'), '--db', str(scoredb), '--threads', threads], log)
        command = [diamond, 'blastp', '--query', str(work/'master.faa'), '--db', str(scoredb),
                   '--threads', threads, '--ultra-sensitive', '--swipe', '--no-ranking',
                   '--evalue', str(cfg['score_evalue']), '--max-target-seqs', '0', '--max-hsps', '0',
                   '--outfmt', '6', 'qseqid', 'sseqid', 'bitscore']
        result = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=log, check=True)
    data = json.loads(Path(cfg['base_plot_data']).read_text())
    for line in result.stdout.splitlines():
        _, ident, value = line.split('\t')
        if ident in targets:
            data['scores'][ident] = max(data['scores'].get(ident, float('-inf')), float(value))
    for record in new_aligned:
        info = metadata.get(record.id, {})
        title = info.get('study_title', '')
        if not title:
            raise RuntimeError('Missing ENA study title for '+record.id)
        run, separator, display_id = record.id.partition('|')
        if not separator or run != info.get('run_accession') or not display_id.startswith(run+'_'):
            raise RuntimeError('Unexpected new protein identifier: '+record.id)
        data['members'].append({'protein_id':record.id,'role':'protein','new_day2':1,'new_stat_hit':1,
                                'display_id':display_id,
                                'R':'0','D':'0','C':'0','N':'0','display_taxonomy':'',
                                'protein_name':textwrap.shorten(title, width=75, placeholder='...')})
    (stage/'plot_data.json').write_text(json.dumps(data, indent=2)+'\n')
    plot = json.loads(Path(cfg['base_plot_config']).read_text())
    plot.update(output=str(stage), distinguish_stat_new=True, allow_missing_hit_scores=True,
                figure_title='S_EVE and I_EVE — tree with LOGAN STAT-search proteins',
                subject_summary=f'{len(base)-2:,} existing proteins + {len(new_aligned):,} STAT-search proteins + both queries.',
                source_caption='NEW: green = previous additions; red = proteins from the STAT-guided LOGAN search.',
                query_caption='S_EVE: yellow/red star. I_EVE: purple diamond; retained as a query despite no motif coverage.',
                lineage_caption='New proteins are predicted ORFs overlapping TBLASTN hits and passing xD[DN]x at S_EVE positions 116–119.')
    plot_config = work/'plot.json'; plot_config.write_text(json.dumps(plot, indent=2)+'\n')
    with (stage/'plot.log').open('x') as log:
        run([cfg['python'], cfg['plotter'], str(plot_config)], log)
    (stage/'README.md').write_text(
        '# S_EVE/I_EVE tree with STAT-guided LOGAN proteins\n\n'
        f'This tree retains the existing {len(base)-2} proteins and adds {len(new_aligned)} '
        f'of {len(proteins)} Prodigal proteins from the distance-limited STAT search. '
        'Green NEW squares mark previous additions; red NEW squares mark the STAT-search proteins. '
        'The new proteins retain the required query-projected xD[DN]x motif; '
        'all new-protein motif decisions are listed in `motif_decisions.tsv`. '
        'Protein matches are candidates based on same-strand overlap with TBLASTN HSPs.\n')
    print(f'finished base_rows={len(base)} added={len(new_aligned)} elapsed_seconds={time.monotonic()-started:.1f}', flush=True)
    shutil.rmtree(work)
    print('removed owned intermediate work directory '+str(work), flush=True)


if __name__ == '__main__':
    main()
