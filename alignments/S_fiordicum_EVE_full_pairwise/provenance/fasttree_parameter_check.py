"""One-time approved FastTree parameter comparison for the combined-day alignment."""
import argparse
import collections
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import time
from Bio import Phylo, SeqIO


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def summarize(path, families, groups, expected):
    tree = Phylo.read(path, 'newick')
    tips = tree.get_terminals()
    assert len(tips) == len(expected) and {t.name for t in tips} == expected
    descendants = {}
    for node in tree.find_clades(order='postorder'):
        descendants[node] = {node.name} if node.is_terminal() else set().union(*(descendants[c] for c in node.clades))
    edges = []
    for node, ids in descendants.items():
        if node is not tree.root:
            edges.extend([(ids, node.confidence), (expected-ids, node.confidence)])
    result = {}
    for label, selected in groups.items():
        selected = set(selected)
        candidates = [(ids, support) for ids, support in edges if selected <= ids]
        if candidates:
            ids, support = min(candidates, key=lambda item: len(item[0]))
        else:
            ids, support = expected, None
        extras = ids-selected
        result[label] = dict(requested=len(selected),smallest_enclosing_edge_side=len(ids),
            exclusive_split=ids==selected,support=support,
            extra_family_counts=dict(collections.Counter(families.get(x) or 'unassigned' for x in extras)),
            extra_ids=sorted(extras) if len(extras)<=20 else None)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();c=json.loads(args.config.read_text());out=Path(c['output']);out.mkdir(exist_ok=True,parents=True)
    original={r.id:str(r.seq) for r in SeqIO.parse(c['alignment'],'fasta')}
    expected=set(original);assert len(expected)==c['expected_rows']
    # Restore the baseline input order, before it was sorted for the figure.
    order=[c['query1']]+sorted(expected-{c['query1']})
    projected={key:''.join(x for x in original[key] if not x.islower()) for key in order}
    assert {len(x) for x in projected.values()}=={c['expected_columns']}
    stream=''.join('>'+key+'\n'+projected[key]+'\n' for key in order)
    data=json.loads(Path(c['plot_data']).read_text());families=data['families']
    groups={key:set(value) for key,value in c['groups'].items()}
    groups['all_labelled_filoviridae']={key for key in expected if families.get(key)=='Filoviridae'}
    assert all(value<=expected for value in groups.values())
    receipt=dict(input_sha256={key:sha(c[key]) for key in ('alignment','baseline_tree','baseline_log','plot_data')},
        input_stream_sha256=hashlib.sha256(stream.encode()).hexdigest(),rows=len(order),columns=c['expected_columns'],
        unique_projected_sequences=len(set(projected.values())),
        method='Unrooted edge bipartitions; smallest edge side containing all selected IDs. Support belongs to that edge, not to selected IDs alone.',
        results={'baseline':dict(parameters=['-nopr','-seed',str(c['seed'])],groups=summarize(c['baseline_tree'],families,groups,expected))})
    def run(variant):
        name=variant['name'];cmd=[c['fasttree'],'-nopr','-seed',str(c['seed'])]+variant['parameters'];start=time.monotonic()
        process=subprocess.run(cmd,input=stream,text=True,capture_output=True)
        (out/(name+'.log')).write_text(process.stderr)
        if process.returncode:raise RuntimeError(name+': FastTree exited '+str(process.returncode))
        path=out/(name+'.nwk');path.write_text(process.stdout)
        result=dict(command=cmd,elapsed_seconds=round(time.monotonic()-start,3),tree_sha256=sha(path),log_sha256=sha(out/(name+'.log')),groups=summarize(path,families,groups,expected))
        print(name+' completed in '+str(result['elapsed_seconds'])+' s',flush=True)
        return name,result
    with concurrent.futures.ThreadPoolExecutor(max_workers=c['parallel_runs']) as pool:
        for name,result in pool.map(run,c['variants']):receipt['results'][name]=result
    assert all(sha(c[key])==value for key,value in receipt['input_sha256'].items()),'Original inputs changed'
    receipt['original_inputs_unchanged']=True;receipt['status']='complete'
    (out/'comparison.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':main()
