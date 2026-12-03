#!/usr/bin/env python3
"""Build COG best-hit and FastME trees and HTML from explicit sequence inputs."""
import argparse
import json
import math
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO


def validate_args(a):
    if not re.fullmatch(r'COG\d+',a.cog_id):raise ValueError('Invalid COG identifier')
    if a.threads<1 or a.max_seqs<1:raise ValueError('Threads and maximum sequences must be positive')
    try:evalue=float(a.evalue)
    except ValueError:raise ValueError('E-value must be a positive finite number') from None
    if not math.isfinite(evalue) or evalue<=0:raise ValueError('E-value must be a positive finite number')
    if not math.isfinite(a.score_min) or not math.isfinite(a.score_max) or a.score_max<=a.score_min:raise ValueError('Score bounds must be finite and maximum must exceed minimum')
    nodes=json.loads(a.nodes.read_text())
    required={'id','name','organism','genome','lineage','source_protein_id','cog_footprint'}
    if any(not required.issubset(n) for n in nodes):raise ValueError('Node metadata is missing required fields: '+', '.join(sorted(required)))
    ids=[n['id'] for n in nodes]
    fasta=[r.id for r in SeqIO.parse(str(a.fasta),'fasta')]
    if len(ids)<2 or len(set(ids))!=len(ids) or len(fasta)!=len(set(fasta)) or set(ids)!=set(fasta):
        raise ValueError('FASTA and node metadata must contain the same unique IDs, with at least two proteins')
    if a.max_seqs<len(ids):raise ValueError('--max-seqs must be at least the number of input proteins')
    if any(not x or any(c.isspace() or c in '():,;[]' for c in x) for x in ids):raise ValueError('Node IDs cannot contain whitespace or Newick punctuation')
    for p in (a.output_dir,a.mmseqs_work):
        q=p.resolve()
        if q==Path('/tmp') or Path('/tmp') in q.parents or q==Path('/var/tmp') or Path('/var/tmp') in q.parents:
            raise ValueError('Output and MMseqs database workspace must not be in /tmp or /var/tmp')
    if a.trees in ('fastme','both') and not a.fastme:raise ValueError('--fastme is required for the FastME tree')
    if a.trees in ('besthit','both') and not a.graphviz:raise ValueError('--graphviz is required for the best-hit tree')
    if a.trees in ('besthit','both') and a.layout_seed is None:raise ValueError('--layout-seed is required for the best-hit tree')
    binaries=[a.mmseqs]+([a.fastme] if a.trees in ('fastme','both') else [])+([a.graphviz] if a.trees in ('besthit','both') else [])
    for binary in binaries:
        if shutil.which(str(binary)) is None:raise FileNotFoundError('Executable not found: '+str(binary))
    if not a.neighborhoods.is_file():raise FileNotFoundError(a.neighborhoods)
    neighborhoods=json.loads(a.neighborhoods.read_text()).get('neighborhoods',{})
    missing=sorted({n['source_protein_id'] for n in nodes}-neighborhoods.keys())
    if missing:raise ValueError(f'Neighborhood data miss {len(missing)} proteins: {missing[:5]}')
    return len(ids)


def run_command(command, stdout=None):
    print('+',shlex.join(str(x) for x in command),flush=True)
    result=subprocess.run([str(x) for x in command],stdout=stdout,stderr=subprocess.STDOUT if stdout else None,check=False)
    if result.returncode:raise RuntimeError(f'Command exited {result.returncode}: {command[0]}')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('cog-id','mmseqs','evalue'):
        p.add_argument('--'+name,required=True)
    p.add_argument('--fastme',help='FastME executable; required for fastme or both')
    p.add_argument('--graphviz',help='Graphviz layout executable; required for besthit or both')
    p.add_argument('--trees',choices=['besthit','fastme','both'],required=True)
    p.add_argument('--sequence-kind',choices=['protein','domain'],required=True)
    for name in ('fasta','nodes','neighborhoods','output-dir','mmseqs-work'):
        p.add_argument('--'+name,type=Path,required=True)
    for name in ('threads','max-seqs','prefilter-mode'):
        p.add_argument('--'+name,type=int,required=True)
    p.add_argument('--layout-seed',type=int,help='Graphviz seed; required for besthit or both')
    for name in ('score-min','score-max'):
        p.add_argument('--'+name,type=float,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--plan',action='store_true',help='Validate inputs and print storage estimate; do not create files')
    mode.add_argument('--run',action='store_true',help='Execute the workflow')
    a=p.parse_args();n=validate_args(a);out=a.output_dir.resolve();work=a.mmseqs_work.resolve();here=Path(__file__).resolve().parent
    if out==work or out in work.parents or work in out.parents:raise ValueError('Output and MMseqs workspace must be separate directories')
    print(f'{n} proteins; {n*n:,} directional matches; persistent score and significance matrices {2*n*n+2*n*(n-1):,} bytes.',flush=True)
    print('Additional space for MMseqs results/workspace, text distances, graphs and HTML is not included.',flush=True)
    if a.trees in ('fastme','both'):print(f'Each dense float64 FastME distance-sized matrix uses {8*n*n:,} bytes of memory; multiple matrices and sparse graph data may coexist.',flush=True)
    print('Output directory:',out,'; MMseqs workspace:',work,flush=True)
    print('Common outputs: mmseqs_hits.tsv, scores.u16, significance.f32.',flush=True)
    if a.trees in ('besthit','both'):print('Best-hit outputs: besthit_tree.svg, besthit_edges.tsv, besthit_tree.html.',flush=True)
    if a.trees in ('fastme','both'):print('FastME outputs: fastme_distances.phy, fastme_tree.nwk, fastme.info, fastme.log, fastme_tree.html.',flush=True)
    print('MMseqs2 settings: E-value',a.evalue,'; max-seqs',a.max_seqs,'; prefilter mode',a.prefilter_mode,'; threads',a.threads,flush=True)
    print('Score bounds:',a.score_min,a.score_max,flush=True)
    if a.trees in ('besthit','both'):print('Graph layout seed:',a.layout_seed,flush=True)
    if a.trees in ('fastme','both'):print('FastME method: BIONJ.',flush=True)
    if a.plan:return
    if out.exists() and any(out.iterdir()):raise FileExistsError('Output directory is not empty: '+str(out))
    if work.exists():raise FileExistsError('MMseqs workspace already exists: '+str(work))
    out.mkdir(parents=True,exist_ok=True)
    hits=out/'mmseqs_hits.tsv';scores=out/'scores.u16';significance=out/'significance.f32';svg=out/'besthit_tree.svg';edges=out/'besthit_edges.tsv';distances=out/'fastme_distances.phy';tree=out/'fastme_tree.nwk';info=out/'fastme.info';log=out/'fastme.log'
    run_command([a.mmseqs,'easy-search',a.fasta,a.fasta,hits,work,'--threads',a.threads,'-e',a.evalue,'--max-seqs',a.max_seqs,'--prefilter-mode',a.prefilter_mode,'--createdb-mode','0','--format-output','query,target,evalue,bits'])
    run_command([sys.executable,here/'prepare_cog_matrices.py','--nodes',a.nodes,'--fasta',a.fasta,'--hits',hits,'--scores',scores,'--significance',significance])
    if a.trees in ('besthit','both'):
        run_command([sys.executable,here/'plot_cog_maximum_spanning_tree.py','--scores',scores,'--proteins',a.nodes,'--output',svg,'--edges',edges,'--graphviz',a.graphviz,'--layout-seed',a.layout_seed,'--node-kind','domain entries','--cog-id',a.cog_id])
        run_command([sys.executable,here/'build_cog_besthit_html.py','--cog-id',a.cog_id,'--sequence-kind',a.sequence_kind,'--proteins',a.nodes,'--edges',edges,'--svg',svg,'--significance',significance,'--template',here/'cog1061_network_template.html','--heatmap-template',here/'cog1061_heatmap_template.html','--output',out/'besthit_tree.html','--node-kind','domain entries','--domain-fasta',a.fasta,'--score-min',a.score_min,'--score-max',a.score_max,'--neighborhoods',a.neighborhoods,'--neighborhood-script',here/'cog_besthit_neighborhoods.js'])
    if a.trees in ('fastme','both'):
        run_command([sys.executable,here/'prepare_cog_fastme_matrix.py','--nodes',a.nodes,'--scores',scores,'--output',distances,'--score-min',a.score_min,'--score-max',a.score_max])
        with log.open('x') as f:run_command([a.fastme,'-i',distances,'-o',tree,'-I',info,'-m','I','-T',a.threads],stdout=f)
        run_command([sys.executable,here/'build_cog_fastme_html.py','--cog-id',a.cog_id,'--sequence-kind',a.sequence_kind,'--tree',tree,'--proteins',a.nodes,'--domain-fasta',a.fasta,'--template',here/'cog_fastme_template.html','--output',out/'fastme_tree.html','--fastme-info',info,'--fastme-log',log,'--neighborhoods',a.neighborhoods])
    print('Completed',a.trees,'tree workflow in',out,flush=True)


if __name__=='__main__':
    main()
