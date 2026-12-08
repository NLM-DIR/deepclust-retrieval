#!/usr/bin/env python3
"""Rebuild the existing S_EVE tree after LOGAN contig revalidation.

All paths and executable settings are supplied in an external JSON config.
Alignment, motif filtering, tree inference, and plotting use existing scripts.
"""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def proteins(path):
    out = {}
    for record in SeqIO.parse(path, 'fasta'):
        if record.id in out:
            raise ValueError('Duplicate protein ID: ' + record.id)
        out[record.id] = str(record.seq).upper().rstrip('*')
    return out


def run(cfg):
    stage = Path(cfg['stage'])
    if stage.exists():
        raise FileExistsError('Staging path already exists: ' + str(stage))
    target = Path(cfg['destination'])
    original = proteins(cfg['old_proteins'])
    retained = proteins(cfg['retained_proteins'])
    updated = proteins(cfg['updated_proteins'])
    with open(cfg['revalidation_table']) as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    groups = {}
    for row in rows:
        if row['protein_id'] not in original:
            raise ValueError('Unexpected protein in revalidation table: ' + row['protein_id'])
        groups.setdefault(row['protein_id'], []).append(row)
    old = {identifier: original[identifier] for identifier in groups}
    if not set(retained) <= set(old):
        raise ValueError('Retained FASTA includes an unexpected protein')
    with open(cfg['previous_tree_decisions']) as handle:
        previous = {row['protein_id']: row for row in csv.DictReader(handle, delimiter='\t')}
    if set(previous) != set(old):
        raise ValueError('Previous decisions do not cover the revalidated proteins')

    chosen = {}
    changes = []
    for identifier in sorted(old):
        matches = groups[identifier]
        row = matches[0]
        newseq = old[identifier]
        action = 'original_unresolved'
        if len(matches) == 1 and row['status'] == 'matched':
            key = (identifier + '|' + row['new_contig'] + '|' + row['orf_start'] +
                   '-' + row['orf_end'] + '|' + row['orf_strand'])
            if key not in updated:
                raise ValueError('Missing matched protein FASTA record: ' + key)
            newseq = updated[key]
            action = 'unchanged' if newseq == old[identifier] else 'replaced'
        if identifier in retained:
            if retained[identifier] != newseq:
                raise ValueError('Retained protein differs from revalidation decision: ' + identifier)
        else:
            if not previous[identifier]['duplicate_of']:
                raise ValueError('Excluded protein has no recorded duplicate: ' + identifier)
            action = 'duplicate_excluded'
        chosen[identifier] = newseq
        changes.append(dict(protein_id=identifier, revalidation_status=row['status'],
                            action=action, old_length=len(old[identifier]),
                            new_length=len(newseq), duplicate_of=previous[identifier]['duplicate_of'], motif_retained=''))

    # Compare complete sequences, not projected alignment rows. Prefer proteins
    # already present in the earlier tree, then the first LOGAN accession.
    base_ids = {r.id for r in SeqIO.parse(cfg['base_alignment'], 'fasta')}
    base_sequences = {}
    base_by_id = {}
    for name in cfg['base_full_fastas']:
        for accession, sequence in proteins(name).items():
            variants = (accession, 'NR_'+accession, 'GenBank_'+accession, 'Mgnify_'+accession)
            for candidate in variants:
                if candidate in base_ids:
                    if candidate in base_by_id and base_by_id[candidate] != sequence:
                        raise ValueError('Conflicting base protein sequences: ' + candidate)
                    base_by_id[candidate] = sequence
                    base_sequences.setdefault(sequence, candidate)
    if set(base_by_id) != base_ids:
        raise ValueError('Missing complete base proteins: ' + ', '.join(sorted(base_ids-set(base_by_id))))
    # The selected FASTA was compared using both protein and full contig.
    # Identical proteins with different or unverified contigs remain separate.
    filtered = {identifier: chosen[identifier] for identifier in sorted(retained)}
    if not filtered:
        raise ValueError('No distinct LOGAN proteins remain for alignment')

    stage.mkdir()
    try:
        candidate = stage/'logan_candidates.faa'
        SeqIO.write([SeqRecord(Seq(seq), id=identifier, description='')
                     for identifier, seq in filtered.items()], candidate, 'fasta')
        build = dict(output=str(stage), base_alignment=cfg['base_alignment'],
                     mgnify_proteins=str(candidate), protein_id_prefix='',
                     protein_source='LOGAN', mmseqs=cfg['mmseqs'],
                     threads=cfg['threads'], fasttree=cfg['fasttree'], seed=cfg['seed'])
        build_config = stage/'build.json'
        build_config.write_text(json.dumps(build, indent=2)+'\n')
        subprocess.run([cfg['python'], cfg['alignment_builder'], '--mgnify', str(build_config)], check=True)

        tree = Phylo.read(stage/'query_anchored.tree.nwk', 'newick')
        tree.ladderize()
        order = [t.name for t in tree.get_terminals()]
        alignment = {r.id:r for r in SeqIO.parse(stage/'query_anchored.a3m', 'fasta')}
        if set(order) != set(alignment):
            raise ValueError('Tree and alignment IDs do not match')
        with (stage/'motif_decisions.tsv').open() as h:
            motif = {row['protein_id']:row for row in csv.DictReader(h,delimiter='\t')}
        for row in changes:
            if row['protein_id'] in motif:
                row['motif_retained'] = motif[row['protein_id']]['retained']
        with (stage/'revalidation_tree_changes.tsv').open('w') as h:
            writer = csv.DictWriter(h,fieldnames=list(changes[0]),delimiter='\t',lineterminator='\n')
            writer.writeheader(); writer.writerows(changes)

        with (stage/'logan_positions.tsv').open('w') as h:
            writer=csv.writer(h,delimiter='\t',lineterminator='\n')
            writer.writerow(['tree_row','protein_id','master_first_position','master_last_position','motif_116_119'])
            for index, identifier in enumerate(order,1):
                if identifier not in filtered:
                    continue
                projected=''.join(c for c in str(alignment[identifier].seq) if not c.islower())
                positions=[i for i,c in enumerate(projected,1) if c != '-']
                writer.writerow([index,identifier,positions[0],positions[-1],projected[115:119]])

        # Recompute query scores for all selected LOGAN proteins using DIAMOND;
        # retaining their former scores would misrepresent changed sequences.
        scoring = stage/'score_db'
        subprocess.run([cfg['diamond'],'makedb','--in',str(candidate),'--db',str(scoring),
                        '--threads',str(cfg['threads'])],check=True,stdout=subprocess.DEVNULL)
        result=subprocess.run([cfg['diamond'],'blastp','--query',str(stage/'master.faa'),
            '--db',str(scoring),'--threads',str(cfg['threads']),'--ultra-sensitive','--swipe',
            '--no-ranking','--evalue',str(cfg['score_evalue']),'--max-target-seqs','0',
            '--max-hsps','0','--outfmt','6','qseqid','sseqid','bitscore'],
            check=True,text=True,capture_output=True)
        scores = {}
        for line in result.stdout.splitlines():
            _, identifier, value = line.split('\t')
            scores[identifier] = max(scores.get(identifier, float('-inf')),float(value))

        data=json.loads(Path(cfg['plot_data']).read_text())
        data['members']=[row for row in data['members'] if row['protein_id'] in alignment]
        data['scores']={key:value for key,value in data['scores'].items() if key in alignment}
        for identifier in filtered:
            if identifier in alignment:
                if identifier not in scores:
                    raise ValueError('No score for retained LOGAN protein: '+identifier)
                data['scores'][identifier]=scores[identifier]
        expected=set(alignment)-{data['query1']}
        if set(data['scores']) != expected:
            raise ValueError('Tree contains missing or extra plot scores')
        (stage/'plot_data.json').write_text(json.dumps(data,indent=2)+'\n')
        plot=json.loads(Path(cfg['plot_config']).read_text())
        plot['output']=str(stage)
        count=sum(identifier in alignment for identifier in filtered)
        plot['subject_summary']=f'{len(alignment)-2:,} motif-filtered proteins + S_EVE and I_EVE; {count:,} LOGAN proteins.'
        plot_config=stage/'plot.json';plot_config.write_text(json.dumps(plot,indent=2)+'\n')
        subprocess.run([cfg['python'],cfg['plotter'],str(plot_config)],check=True)

        # Refuse to overwrite changes made after this coordinator was prepared.
        files=['query_anchored.a3m','query_anchored.tree.nwk','query_anchored.tree.png',
               'query_anchored.conservation.tsv','motif_decisions.tsv','logan_positions.tsv',
               'plot_data.json','README.md','revalidation_tree_changes.tsv']
        paths=[str(target/name) for name in files if (target/name).exists()]
        status=subprocess.check_output(['git','status','--porcelain','--',*paths],cwd=cfg['repository'],text=True)
        if status.strip():
            raise RuntimeError('Existing tree outputs have uncommitted changes: '+status)
        previous=(target/'README.md').read_text()
        historical_marker='The following historical section describes the original tree and search.\n\n'
        if previous.split('\n',1)[1].lstrip().startswith('## Tree rebuilt with revalidated LOGAN proteins'):
            if historical_marker not in previous:
                raise ValueError('Cannot find the end of the earlier revalidation summary')
            title=previous.split('\n',1)[0]
            previous=title+'\n\n'+previous.split(historical_marker,1)[1]
        replaced=sum(r['action']=='replaced' for r in changes)
        unresolved=sum(r['action']=='original_unresolved' for r in changes)
        duplicates=sum(r['action']=='duplicate_excluded' for r in changes)
        update=(f'## Tree rebuilt with revalidated LOGAN proteins\n\n'
                f'The tree was rebuilt from current-contig revalidation: {replaced} original '
                f'LOGAN protein sequences were replaced, {unresolved} unresolved or ambiguous '
                f'proteins retained their original sequence, and {duplicates} accession '
                f'with an identical protein and full contig was excluded. Proteins with '
                f'different or unverified nucleotide contexts are retained separately. '
                f'After applying the same S_EVE motif rule, '
                f'{count} LOGAN proteins remain in the tree. [Replacement decisions]'
                f'(revalidation_tree_changes.tsv) record each accession.\n\n'
                f'The following historical section describes the original tree and search.\n\n')
        head, body = previous.split('\n',1)
        (stage/'README.md').write_text(head+'\n\n'+update+body.lstrip())
        for name in files:
            shutil.copy2(stage/name,target/name)
        print(json.dumps(dict(replaced=replaced,unresolved=unresolved,duplicates=duplicates,
                              retained_logan=count,tips=len(alignment)),indent=2),flush=True)
    finally:
        shutil.rmtree(stage)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: rebuild_logan_revalidated.py CONFIG.json')
    run(json.loads(Path(sys.argv[1]).read_text()))
