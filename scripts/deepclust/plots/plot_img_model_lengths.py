#!/usr/bin/env python3
"""Select IMG model hits, batch-map their union, and plot full scaffold lengths."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[3]))

import argparse
from collections import Counter,defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

from scripts.deepclust.plots.plot_mgnify_all_model_lengths import summarize
from scripts.deepclust.plots.fit_mgnify_scaffold_length_tail import run as draw


def summarize_mapping(cfg, data, mapping_table):
    """Build model receipts from one completed mapping export; no provider requests."""
    root=Path(cfg['output_directory']);root.mkdir(parents=True,exist_ok=True)
    source_fingerprint=data['hits_sha256']
    mapped=defaultdict(dict);unresolved=Counter()
    with Path(mapping_table).open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['nucleotide_id'] and r['nucleotide_length'] and int(r['nucleotide_length'])>0:
                key=(r['taxon'],r['nucleotide_id']);length=int(r['nucleotide_length'])
                prior=mapped[r['protein_id']].get(key)
                assert prior is None or prior[0]==length,'Conflicting scaffold lengths'
                mapped[r['protein_id']][key]=(length,r['sequence_kind'])
            else:unresolved[r['reason']]+=1
    receipts=[];results=[];figures=Path(cfg['figure_directory']);figures.mkdir(parents=True,exist_ok=True)
    for model in data['expected']:
        proteins=data['members'][model];lengths=Counter();kinds=Counter();parents=set();found=0
        for protein in proteins:
            links=mapped.get(protein,{})
            if links:found+=1
            for key,(length,kind) in links.items():lengths[length]+=1;kinds[kind]+=1;parents.add(key)
        plot=dict(cfg['plot'],model=model,title=cfg['title_template'].format(model=model),
                  output_png=str(figures/cfg['figure_filename_template'].format(model=model)))
        result=dict(stage='complete',config=plot,selected_proteins=len(proteins),proteins_with_valid_lengths=found,
                    proteins_without_valid_lengths=len(proteins)-found,plotted_links=sum(lengths.values()),
                    distinct_scaffolds=len(parents),sequence_kinds=dict(kinds),hits_sha256=source_fingerprint,
                    **summarize(lengths,plot['histogram_bins'],plot['percentiles']))
        path=root/(model+'.json');path.write_text(json.dumps(result,indent=2)+'\n');receipts.append(str(path));results.append(result)
    return receipts, results, len(mapped), dict(unresolved)


def run(cfg):
    root=Path(cfg['output_directory']);root.mkdir(parents=True,exist_ok=True)
    state={}
    def status(stage,**kw):
        state.update(stage=stage,updated=time.time(),**kw)
        (root/'status.json').write_text(json.dumps(state,indent=2)+'\n')
        print(json.dumps(dict(stage=stage,**kw)),flush=True)
    models={r['model']:r['expected_hit_rows'] for r in cfg['models']}
    selected=root/'selected.json'
    receipt=json.loads(Path(cfg['completion_receipt']).read_text())
    assert receipt['status']=='complete'
    source_fingerprint=receipt['outputs']['hits']['sha256']
    if selected.exists():
        data=json.loads(selected.read_text())
        assert data['hits_sha256']==source_fingerprint and data['expected']==models
    else:
        status('selecting_hits');members={m:set() for m in models};counts=Counter();digest=hashlib.sha256()
        with Path(cfg['hits']).open('rb') as f:
            header=next(f);digest.update(header);names=header.rstrip(b'\n').split(b'\t')
            pi,mi=names.index(b'target'),names.index(b'model');wanted={m.encode():m for m in models}
            for total,line in enumerate(f,1):
                digest.update(line);values=line.split(b'\t',max(pi,mi)+1)
                if values[mi] in wanted and b'_JGI_' in values[pi]:
                    model=wanted[values[mi]];members[model].add(values[pi].decode());counts[model]+=1
                if total%cfg['progress_rows']==0:status('selecting_hits',rows_read=total)
        assert total==receipt['outputs']['hits']['rows'] and digest.hexdigest()==source_fingerprint
        assert dict(counts)==models,(dict(counts),models)
        data=dict(hits_sha256=source_fingerprint,expected=models,members={m:sorted(p) for m,p in members.items()})
        selected.write_text(json.dumps(data)+'\n')
    union=sorted({p for ps in data['members'].values() for p in ps})
    inp=root/'proteins.txt';inp.write_text('\n'.join(union)+'\n')
    status('mapping',unique_proteins=len(union),models=list(models))
    command=[sys.executable,'-u',cfg['retrieval_script'],'--input',str(inp),'--output',str(root/'mapping'),
             '--cache',cfg['metadata_cache'],'--config',cfg['mapping_config'],'--mapping-only']
    completed=subprocess.run(command,check=False)
    if completed.returncode not in (0,1):
        raise RuntimeError('Mapping command failed before producing a usable report')
    report=json.loads((root/'mapping/report.json').read_text())
    if report.get('status') not in ('complete','finished_with_unresolved') or report.get('unique_proteins')!=len(union):
        raise ValueError('Mapping report does not account for the complete requested set')
    receipts, results, mapped_count, unresolved = summarize_mapping(cfg, data, root/'mapping/protein_to_nucleotide.tsv')
    status('plotting');draw(dict(cfg['regression'],receipts=receipts))
    status('complete',model_receipts=receipts,unique_proteins=len(union),mapped_unique_proteins=mapped_count,
           unresolved_reasons=dict(unresolved),hits_sha256=source_fingerprint,
           model_counts=[{k:r[k] for k in ['selected_proteins','proteins_with_valid_lengths','proteins_without_valid_lengths','plotted_links','distinct_scaffolds','sequence_kinds']}|{'model':r['config']['model']} for r in results])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
