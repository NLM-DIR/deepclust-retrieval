"""One-time GDNQ coverage subsets of the completed S_fiordicum_EVE alignment."""
from pathlib import Path
import csv
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
from Bio import Phylo, SeqIO


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main(config_path):
    c = json.loads(config_path.read_text())
    source = Path(c['source_directory'])
    output = Path(c['output_directory'])
    records = list(SeqIO.parse(source / 'query_anchored.a3m', 'fasta'))
    by_id = {r.id: r for r in records}
    assert len(by_id) == len(records)
    query = c['query_id']
    project = lambda r: ''.join(x for x in str(r.seq) if not x.islower())
    start, end = c['query_start'] - 1, c['query_end']
    assert project(by_id[query])[start:end] == c['motif']
    assert all(len(project(r)) == len(project(by_id[query])) for r in records)
    input_names = ['query_anchored.a3m', 'query_anchored.tree.nwk',
                   'query_anchored.tree.png', 'query_columns.conserved.png',
                   'protein_source_membership.tsv', 'protein_membership_and_scores.tsv',
                   'nr_added_alignment_scores.tsv', 'nr_overlap_and_lineage.tsv',
                   'ncbi_family_lineages.tsv']
    original_hashes = {n: sha(source/n) for n in input_names}
    with (source/'protein_source_membership.tsv').open() as handle:
        members = list(csv.DictReader(handle, delimiter='\t'))
    decisions = []
    for row in members:
        window = project(by_id[row['protein_id']])[start:end]
        decisions.append({**row, 'query_positions': f'{start+1}-{end}',
            'aligned_residues': window, 'gap_free': int('-' not in window),
            'exact_motif': int(window == c['motif'])})
    covered = {r['protein_id'] for r in decisions if r['gap_free']}
    exact = {r['protein_id'] for r in decisions if r['exact_motif']}
    assert exact <= covered
    assert len(covered) == c['expected_gap_free_proteins']
    assert len(exact) == c['expected_exact_proteins']
    folders = {key: output/key for key in ['gdnq_covered', 'gdnq_exact']}
    for folder in folders.values():
        folder.mkdir(exist_ok=False)
    with (folders['gdnq_covered']/'filter_decisions.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(decisions[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(decisions)
    for key, selected in [('gdnq_covered', covered), ('gdnq_exact', exact)]:
        with (folders[key]/'query_anchored.a3m').open('w') as handle:
            for record in records:
                if record.id == query or record.id in selected:
                    handle.write('>'+record.description+'\n'+str(record.seq)+'\n')
    command = [c['fasttree'], '-nopr', '-seed', str(c['seed'])]
    stream = ''.join('>'+r.id+'\n'+project(r)+'\n' for r in records if r.id == query or r.id in covered)
    result = subprocess.run(command, input=stream, text=True, capture_output=True, check=True)
    folder = folders['gdnq_covered']
    (folder/'query_anchored.tree.nwk').write_text(result.stdout)
    (folder/'tree.log').write_text(result.stderr)
    tree = Phylo.read(folder/'query_anchored.tree.nwk', 'newick')
    assert {t.name for t in tree.get_terminals()} == covered | {query}
    assert len(tree.get_terminals()) == len(covered)+1
    print('Fresh FastTree inference complete:', len(covered)+1, 'tips', flush=True)
    plot_path = Path(c['tree_plot_script'])
    spec = importlib.util.spec_from_file_location('eve_tree', plot_path)
    plot = importlib.util.module_from_spec(spec); spec.loader.exec_module(plot)
    sets = {key: {r['protein_id'] for r in members if r[key]=='1'} & covered for key in 'RDCN'}
    with (source/'ncbi_family_lineages.tsv').open() as handle:
        families = {r['accession']: r['family'] for r in csv.DictReader(handle, delimiter='\t')}
    with (source/'nr_overlap_and_lineage.tsv').open() as handle:
        metadata = list(csv.DictReader(handle, delimiter='\t'))
    scores = {k:v for k,v in plot.hit_bit_scores(source).items() if k in covered}
    plot.draw_tree(tree, *(sets[k] for k in 'RDCN'), query,
        {r['protein_id']:r['display_taxonomy'] for r in members if r['display_taxonomy']},
        [], folder/'query_anchored.tree.png',
        {r['tree_tip']:families.get(r['accession'],'') for r in metadata}, c['family_colors'],
        {r['tree_tip']:r['protein_name'] for r in metadata}, scores,
        'S. fiordicum EVE — no gaps at GDNQ query positions 116–119')
    for key, selected in [('gdnq_covered', covered), ('gdnq_exact', exact)]:
        folder = folders[key]
        pc = {'repository': str(output), 'repository_result_path': key,
              'report_font_dir': c['report_font_dir'],
              'alignment_tree_path': str(folders['gdnq_covered']/'query_anchored.tree.nwk'),
              'alignment_allow_tree_subset': key == 'gdnq_exact',
              'alignment_filter_caption': c['captions'][key]}
        (folder/'plot_config.json').write_text(json.dumps(pc, indent=2)+'\n')
        plotted = subprocess.run([c['python'], c['alignment_plot_script'], '--config', str(folder/'plot_config.json')],
                                 text=True, capture_output=True, check=True)
        validation = json.loads(plotted.stdout)
        new_records = list(SeqIO.parse(folder/'query_anchored.a3m', 'fasta'))
        assert {r.id for r in new_records} == selected | {query}
        assert all((r.description,str(r.seq)) == (by_id[r.id].description,str(by_id[r.id].seq)) for r in new_records)
        for r in new_records:
            if r.id == query: continue
            window = project(r)[start:end]
            assert ('-' not in window) if key == 'gdnq_covered' else (window == c['motif'])
        receipt = {'status':'complete', 'query_id':query, 'query_positions':[start+1,end],
            'query_motif':c['motif'], 'selection':c['captions'][key],
            'original_proteins':len(members), 'retained_proteins':len(selected),
            'removed_proteins':len(members)-len(selected), 'query_retained':True,
            'sequences_and_headers_unchanged':True, 'full_186_columns_retained':True,
            'lowercase_insertions_preserved_in_a3m':True, 'alignment_validation':validation,
            'source_input_sha256':original_hashes, 'config_sha256':sha(config_path),
            'script_sha256':sha(__file__), 'plot_scripts_sha256':{str(p):sha(p) for p in [plot_path,Path(c['alignment_plot_script'])]},
            'source_memberships':{k:sum(r[k]=='1' and r['protein_id'] in selected for r in members) for k in 'RDCN'}}
        if key == 'gdnq_covered':
            receipt.update(fasttree_command=command, fasttree_model='JTT+CAT20',
                tree_inferred_anew_not_pruned=True, tree_tips=len(selected)+1,
                bit_score_range=[min(scores.values()),max(scores.values())],query_strength=1.0)
        else:
            receipt.update(tree_inference='Not requested for this alignment-only subset',
                row_order='Relative order in the freshly inferred gap-free GDNQ tree',
                ordering_tree_sha256=sha(folders['gdnq_covered']/'query_anchored.tree.nwk'))
        receipt['output_sha256']={p.name:sha(p) for p in folder.iterdir() if p.is_file()}
        (folder/'complete.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(key, json.dumps(validation), flush=True)
    assert original_hashes == {n:sha(source/n) for n in input_names}
    for key,folder in folders.items():
        destination = source/key
        assert not destination.exists(), destination
        shutil.copytree(folder,destination)
    print('Both subsets validated and copied to the repository',flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
