#!/usr/bin/env python3
"""Extract an entire indexed cluster, score all members exhaustively, and plot best-HSP scores."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import json
import math
from pathlib import Path
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import sha, write_tsv
from scripts.deepclust.search.evaluate_representative_search import command, best_rows, distribution, save


def plot(config, best, total, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    cutoff = config['acceptance_evalue']
    representative = best.get(config['cluster'])
    accepted = [r for r in best.values() if float(r['evalue']) <= cutoff]
    rejected = [r for r in best.values() if float(r['evalue']) > cutoff]
    positive = [float(r['evalue']) for r in best.values() if float(r['evalue']) > 0]
    floor = min(positive)/10 if positive else config['zero_evalue_plot_floor']
    def loge(row):return math.log10(max(float(row['evalue']),floor))
    fig, axes = plt.subplots(1,2,figsize=(14,5.6),layout='constrained')
    for ax, field, xlabel in [(axes[0],loge,'log10(E-value); full-database search space'),
                             (axes[1],lambda r:float(r['bitscore']),'Bit score')]:
        all_values = [field(r) for r in best.values()]
        bins = np.linspace(min(all_values)-0.1,max(all_values)+0.1,config['histogram_bins']+1)
        ax.hist([[field(r) for r in rejected],[field(r) for r in accepted]],bins=bins,
                stacked=True,color=['#8095aa','#df702c'],label=[f'E > {cutoff:g}: {len(rejected):,}',f'E ≤ {cutoff:g}: {len(accepted):,}'],
                edgecolor='white',linewidth=0.25)
        ax.set_yscale(config['count_axis_scale']);ax.set_ylabel('Proteins per bin (log scale)' if config['count_axis_scale']=='log' else 'Proteins per bin')
        ax.set_xlabel(xlabel);ax.grid(axis='y',alpha=0.2);ax.set_axisbelow(True)
        ax.spines[['top','right']].set_visible(False)
    axes[0].axvline(math.log10(cutoff),color='#b53f24',linestyle='--',linewidth=1.4,label=f'Acceptance threshold: {cutoff:g}')
    if representative is not None:
        axes[0].axvline(loge(representative),color='#7137a8',linewidth=2,
                       label=f"Representative: E = {float(representative['evalue']):,.6g}")
        axes[1].axvline(float(representative['bitscore']),color='#7137a8',linewidth=2,
                       label=f"Representative: {float(representative['bitscore']):.1f} bits")
    else:
        for ax in axes:
            ax.text(0.98,0.98,'Representative: no reported alignment',transform=ax.transAxes,
                    ha='right',va='top',color='#7137a8',fontsize=9)
    axes[0].legend(fontsize=9,loc='upper left')
    axes[1].legend(fontsize=9,loc='upper right')
    axes[0].set_title('E-value distribution');axes[1].set_title('Bit-score distribution')
    fig.suptitle(f"{config['cluster']} — all {total:,} cluster members\nQuery {config['query_label']}; {len(best):,} aligned; {total-len(best):,} without a reported alignment",fontsize=14)
    zero = sum(float(r['evalue'])==0 for r in best.values())
    fig.supxlabel(f"One best local HSP per member; exhaustive DIAMOND --swipe; database size {config['full_database_letters']:,} residues.\n"
                  +f"Significance cutoff {cutoff:g} is marked, not used to truncate the histogram. Zero E-values: {zero:,}." ,fontsize=9)
    fig.savefig(output,dpi=config['dpi']);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',required=True)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--plot-only',action='store_true')
    mode.add_argument('--align-only',action='store_true');args=parser.parse_args()
    c=json.loads(Path(args.config).read_text());out=Path(c['output']);out.mkdir(exist_ok=True)
    manifest=json.loads(Path(c['manifest']).read_text());columns=manifest['columns']+['score']
    if c['full_database_letters']!=manifest['full_database_letters'] or sha(c['query'])!=manifest['query_sha256']:
        raise ValueError('Query/search space differs from full run')
    if args.plot_only:
        receipt=json.loads((out/'alignment_complete.json').read_text())
        if sha(out/'hits.tsv')!=receipt['output_sha256']['hits.tsv']:raise ValueError('Alignment file changed')
        best=best_rows(out/'hits.tsv',columns);plot(c,best,receipt['members'],c['png'])
        receipt['plot_sha256']=sha(c['png'])
        receipt['plot_script_sha256']=sha(__file__)
        receipt['plot_config_sha256']=sha(args.config)
        save(out/'complete.json',receipt);return
    if (out/'alignment_complete.json').exists():raise ValueError('Completed cluster score run exists')
    start=time.monotonic()
    import duckdb
    import pyarrow.parquet as pq
    import pyarrow.compute as pc
    db=duckdb.connect(c['index_database'],read_only=True)
    index=db.execute('SELECT CAST(NMEMBER AS BIGINT),CAST(RowGroup AS BIGINT) FROM clust_idx WHERE CLUSTER=?',[c['cluster']]).fetchall();db.close()
    if len(index)!=1:raise ValueError('Cluster index must identify one cluster')
    total, group=index[0];parquet=pq.ParquetFile(c['sequence_parquet']);members={};groups=[]
    while len(members)<total:
        table=parquet.read_row_group(group,columns=['f0','f1','f2']);selected=table.filter(pc.equal(table['f2'],c['cluster'])).to_pylist()
        if not selected:raise ValueError('Cluster index/row groups do not cover expected members')
        groups.append(group)
        for r in selected:
            if r['f0'] in members:raise ValueError('Duplicate cluster member accession')
            members[r['f0']]=r['f1']
        group+=1
    if len(members)!=total:raise ValueError('Member count mismatch')
    fasta=out/'cluster_members.faa';fasta.write_text(''.join('>'+a+'\n'+s+'\n' for a,s in sorted(members.items())))
    target=out/'cluster_members'
    command([c['makeblastdb'],'-in',fasta,'-dbtype','prot','-blastdb_version','4','-out',target],out/'makeblastdb.log')
    settings=manifest['search_settings']
    argv=[c['diamond'],'blastp','--query',c['query'],'--db',str(target),'--threads',str(c['threads']),
          '--'+settings['sensitivity'],'--swipe','--no-ranking','--evalue',str(c['reporting_evalue']),
          '--max-target-seqs',str(settings['max_target_seqs']),'--max-hsps',str(settings['max_hsps']),
          '--block-size',str(settings['block_size']),'--index-chunks',str(settings['index_chunks']),
          '--dbsize',str(c['full_database_letters']),'--out',str(out/'hits.tsv'),'--outfmt','6']+columns
    align_start=time.monotonic();command(argv,out/'diamond.log');align_seconds=time.monotonic()-align_start
    best=best_rows(out/'hits.tsv',columns)
    if not set(best)<=set(members):raise ValueError('Unexpected aligned accession')
    write_tsv(out/'best_hits.tsv',columns,[best[a] for a in sorted(best)])
    write_tsv(out/'unreported_members.tsv',['accession','length'],[dict(accession=a,length=len(members[a])) for a in sorted(set(members)-set(best))])
    result=dict(status='complete',cluster=c['cluster'],members=total,row_groups=groups,
        aligned=len(best),unreported=total-len(best),passing_acceptance_cutoff=sum(float(r['evalue'])<=c['acceptance_evalue'] for r in best.values()),
        acceptance_evalue=c['acceptance_evalue'],reporting_evalue=c['reporting_evalue'],distribution=distribution(list(best.values())),
        command=argv,alignment_seconds=align_seconds,elapsed_seconds=time.monotonic()-start,
        query_sha256=sha(c['query']),manifest_sha256=sha(c['manifest']),config_sha256=sha(args.config),script_sha256=sha(__file__),
        diamond_sha256=sha(c['diamond']),full_database_letters=c['full_database_letters'],
        sources={k:dict(path=c[k],bytes=Path(c[k]).stat().st_size,mtime_ns=Path(c[k]).stat().st_mtime_ns) for k in ('index_database','sequence_parquet')})
    result['output_sha256']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='config.json'}
    save(out/'alignment_complete.json',result)
    if args.align_only:
        print(json.dumps({k:result[k] for k in ('members','aligned','unreported','passing_acceptance_cutoff','alignment_seconds')},indent=2))
        return
    plot(c,best,total,c['png']);result['plot_sha256']=sha(c['png'])
    result['plot_script_sha256']=sha(__file__)
    result['plot_config_sha256']=sha(args.config)
    result['output_sha256']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='config.json'}
    save(out/'complete.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('command','sources','output_sha256')},indent=2))


if __name__=='__main__':main()
