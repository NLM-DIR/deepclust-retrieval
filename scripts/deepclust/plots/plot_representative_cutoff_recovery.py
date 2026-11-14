#!/usr/bin/env python3
"""Measure representative-only recovery across configured E-value cutoffs and plot it."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import csv
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from scripts.deepclust.search.compare_hit_sequence_duplicates import sha, rows, write_tsv


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--config',required=True)
    ap.add_argument('--reuse-probes',action='store_true',help='Redraw from verified existing probe results without rerunning searches')
    args=ap.parse_args();config=json.loads(Path(args.config).read_text())
    out=Path(config['output']);out.mkdir(exist_ok=True)
    source=json.loads(Path(config['diagnostic_completion']).read_text())
    diagnostics=rows(config['cluster_diagnostics'])
    requested={r['cluster_representative'] for r in diagnostics}
    columns=source['diagnostic_columns'];results=[];commands=[]
    if args.reuse_probes:
        previous=json.loads((out/'complete.json').read_text())
        for key,digest in previous['input_sha256'].items():
            if sha(config[key])!=digest:raise ValueError('Probe input changed')
        if previous['config']['cutoffs']!=config['cutoffs']:raise ValueError('Probe cutoffs changed')
        for file in (out/'representative_recovery.tsv',out/'all_probe_alignments.tsv',out/'probes.log'):
            if sha(file)!=previous['output_sha256'][str(file)]:raise ValueError('Probe output changed')
        results=previous['results'];commands=previous['commands']
    temporary=out/'probe.tsv'
    with open(out/'all_probe_alignments.tsv','a' if args.reuse_probes else 'w') as combined,open(out/'probes.log','a' if args.reuse_probes else 'w') as log:
        writer=csv.DictWriter(combined,fieldnames=['requested_evalue']+columns,delimiter='\t',lineterminator='\n')
        if not args.reuse_probes:writer.writeheader()
        for cutoff in ([] if args.reuse_probes else config['cutoffs']):
            command=source['diagnostic_commands']['seeded_permissive'].copy()
            command[command.index('--evalue')+1]=str(cutoff)
            command[command.index('--out')+1]=str(temporary)
            log.write(json.dumps(dict(cutoff=cutoff,command=command))+'\n');log.flush()
            subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True);commands.append(command)
            with open(temporary) as f:hits=list(csv.DictReader(f,fieldnames=columns,delimiter='\t'))
            ids={r['sseqid'] for r in hits}
            if not ids<=requested:raise ValueError('Unexpected representative ID')
            for r in hits:writer.writerow(dict(requested_evalue=cutoff,**r))
            exhaustive=sum(bool(r['exhaustive_representative_space_evalue']) and float(r['exhaustive_representative_space_evalue'])<=cutoff for r in diagnostics)
            results.append(dict(evalue_cutoff=cutoff,seeded_representatives=len(ids),exhaustive_score_projection=exhaustive))
            print(json.dumps(results[-1]),flush=True)
    write_tsv(out/'representative_recovery.tsv',list(results[0]),results)
    fig,axes=plt.subplots(1,2,figsize=(12,5.1),layout='constrained')
    for ax,upper,title in zip(axes,[config['zoom_max'],max(config['cutoffs'])],['Modest relaxation','Full tested range']):
        subset=[r for r in results if r['evalue_cutoff']<=upper]
        xs=[r['evalue_cutoff'] for r in subset]
        ax.plot(xs,[r['seeded_representatives'] for r in subset],'-o',color='#1764ab',lw=2,ms=4,label='Seeded DIAMOND: measured')
        ax.plot(xs,[r['exhaustive_score_projection'] for r in subset],'--',color='#c26b17',lw=1.8,label='Exhaustive alignment: score projection')
        ax.set_xscale('log');ax.set_xlim(min(config['cutoffs']),upper)
        ax.set_ylim(0,max(r['exhaustive_score_projection'] for r in subset)+8)
        ax.set_title(title);ax.set_xlabel('Representative E-value cutoff (larger = less stringent)')
        ax.set_ylabel(f'Recovered representatives (out of {len(requested)})')
        ax.grid(True,which='major',alpha=.25);ax.spines[['top','right']].set_visible(False)
        for threshold in config['annotate_cutoffs']:
            match=next((r for r in subset if r['evalue_cutoff']==threshold),None)
            if match and match['seeded_representatives']:
                ax.annotate(str(match['seeded_representatives']),(threshold,match['seeded_representatives']),
                            xytext=(-2,-14),textcoords='offset points',ha='right' if threshold==upper else 'center',fontsize=9,color='#1764ab')
    axes[0].legend(loc='upper left',fontsize=8)
    fig.suptitle(f'Recovery of the {len(requested)} previously missed cluster representatives',fontsize=14,fontweight='bold')
    fig.supxlabel(f'Only representatives are counted. Same query, very-sensitive mode and original representative database size.\nBlue points are actual reruns on the {len(requested)}-representative subset; orange uses existing exhaustive scores.',fontsize=9)
    png=Path(config['png']);png.parent.mkdir(exist_ok=True);fig.savefig(png,dpi=config['dpi']);plt.close(fig)
    complete=dict(status='complete',representatives=len(requested),query=source['query'],results=results,
                  counting_unit='Distinct representative accessions only; no cluster-member weighting.',
                  database_letters=source['search_spaces']['representatives'],commands=commands,config=config,
                  script_sha256=sha(__file__),config_sha256=sha(args.config),
                  input_sha256={k:sha(config[k]) for k in ('diagnostic_completion','cluster_diagnostics')},
                  output_sha256={str(p):sha(p) for p in [png,out/'representative_recovery.tsv',out/'all_probe_alignments.tsv',out/'probes.log']})
    (out/'complete.json').write_text(json.dumps(complete,indent=2)+'\n')
    print(str(png),flush=True)


if __name__=='__main__':main()
