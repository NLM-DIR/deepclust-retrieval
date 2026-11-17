#!/usr/bin/env python3
"""Batch analysis of exact model pairs using all reported HMM domain regions.

Run with --config CONFIG. Paths, pair-size threshold, sample size and seed are
explicit configuration. Coordinate separation indicates a fusion-compatible
architecture; this procedure does not establish biological fusion or misassembly.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import time


def fingerprint(path):
    path=Path(path);s=path.stat()
    return dict(path=str(path.resolve()),bytes=s.st_size,mtime_ns=s.st_mtime_ns)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8<<20),b''):h.update(b)
    return h.hexdigest()


def save(path, value):
    path=Path(path);temp=path.with_suffix(path.suffix+'.partial')
    temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(path)


def union(intervals):
    out=[]
    for start,end in sorted({tuple(interval) for interval in intervals}):
        if start<1 or end<start:raise ValueError('Invalid 1-based inclusive interval')
        if out and start<=out[-1][1]+1:out[-1][1]=max(out[-1][1],end)
        else:out.append([start,end])
    return out


def overlap(a,b):
    a,b=union(a),union(b);i=j=total=0
    while i<len(a) and j<len(b):
        total+=max(0,min(a[i][1],b[j][1])-max(a[i][0],b[j][0])+1)
        if a[i][1]<b[j][1]:i+=1
        else:j+=1
    return total


def classify(model_a,model_b,domains):
    a=domains.get(model_a,[]);b=domains.get(model_b,[])
    result=dict(status='missing_domain_coordinates',aligned_overlap_aa=None,
                envelope_overlap_aa=None,aligned_overlap_fraction_shorter=None,
                model_a_alignment_intervals=[],model_b_alignment_intervals=[],
                model_a_envelope_intervals=[],model_b_envelope_intervals=[],target_length=None)
    if not a or not b:return result
    lengths={d['target_length'] for d in a+b}
    if len(lengths)!=1:
        result['status']='inconsistent_target_lengths';return result
    result['target_length']=lengths.pop()
    if any(not(1<=d['envelope_start']<=d['target_start']<=d['target_end']<=d['envelope_end']<=result['target_length']) for d in a+b):
        result['status']='invalid_coordinates';return result
    ua=union([(d['target_start'],d['target_end']) for d in a]);ub=union([(d['target_start'],d['target_end']) for d in b])
    ea=union([(d['envelope_start'],d['envelope_end']) for d in a]);eb=union([(d['envelope_start'],d['envelope_end']) for d in b])
    aligned=overlap(ua,ub);envelopes=overlap(ea,eb)
    shorter=min(sum(y-x+1 for x,y in ua),sum(y-x+1 for x,y in ub))
    result.update(aligned_overlap_aa=aligned,envelope_overlap_aa=envelopes,
                  aligned_overlap_fraction_shorter=aligned/shorter,
                  model_a_alignment_intervals=ua,model_b_alignment_intervals=ub,
                  model_a_envelope_intervals=ea,model_b_envelope_intervals=eb,
                  status='overlapping_regions' if aligned else ('boundary_ambiguous' if envelopes else 'separate_regions'))
    return result


def select(config,record,out):
    size=config['max_pair_proteins'];limit=config['max_proteins_per_pair']
    if limit<1 or (size is not None and size<1):raise ValueError('Invalid pair/sample limit')
    minimum=config['min_pair_proteins']
    if minimum<1 or (size is not None and size<minimum):raise ValueError('Invalid pair population range')
    pairs=[r for r in record['exact_two_model_pairs']['counts'] if r['unique_proteins']>=minimum and (size is None or r['unique_proteins']<=size)]
    if not pairs:raise ValueError('No exact pairs in requested population range')
    keys={tuple(sorted((r['model_a'],r['model_b']))):r['unique_proteins'] for r in pairs}
    spec=dict(source=fingerprint(config['intersections']),pairs=[list(k)+[v] for k,v in sorted(keys.items())],sample_limit=limit,seed=config['sample_seed'])
    path=out/'selected.json'
    if path.exists():
        selected=json.loads(path.read_text())
        if selected['spec']!=spec:raise ValueError('Selection configuration/input changed; use another output directory')
        return selected
    spellings={';'.join(k):k for k in keys}
    spellings.update({';'.join(reversed(k)):k for k in keys})
    seen=Counter();chosen=defaultdict(list);rng=random.Random(config['sample_seed'])
    with gzip.open(config['intersections'],'rt') as f:
        if next(f).rstrip('\n')!='protein_id\tmodel_count\tmodels':raise ValueError('Unexpected intersection header')
        for line in f:
            accession,n,models=line.rstrip('\n').split('\t')
            if n!='2' or models not in spellings:continue
            key=spellings[models];seen[key]+=1
            if len(chosen[key])<limit:chosen[key].append(accession)
            else:
                index=rng.randrange(seen[key])
                if index<limit:chosen[key][index]=accession
    if dict(seen)!=keys:raise ValueError('Pair populations do not match prior census')
    if fingerprint(config['intersections'])!=spec['source']:raise ValueError('Intersection source changed')
    proteins={}
    for key,ids in chosen.items():
        for accession in ids:
            if accession in proteins:raise ValueError('Protein selected for two exact pairs')
            proteins[accession]=list(key)
    result=dict(spec=spec,proteins=proteins,pairs=[dict(model_a=k[0],model_b=k[1],population=keys[k],selected=len(chosen[k])) for k in sorted(keys)])
    save(path,result);return result


def extract(config,selected,out):
    source=Path(config['domains']);target=out/'selected_domains.tsv';receipt=out/'domain_extraction.json'
    spec=dict(source=fingerprint(source),selected_sha256=sha(out/'selected.json'),expected_domain_rows=config['expected_domain_rows'])
    if receipt.exists():
        prior=json.loads(receipt.read_text())
        if prior['spec']!=spec or sha(target)!=prior['output_sha256']:raise ValueError('Domain extraction cache differs')
        return prior
    wanted={a.encode() for a in selected['proteins']};rows=matched=0;partial=target.with_suffix('.partial.tsv')
    with source.open('rb') as f,partial.open('wb') as g:
        header=f.readline()
        if not header.startswith(b'shard\ttarget\ttarget_accession\ttarget_length\tmodel\t'):raise ValueError('Unexpected domain header')
        g.write(header)
        for line in f:
            first=line.find(b'\t');last=line.find(b'\t',first+1)
            if first<0 or last<0:raise ValueError('Malformed domain row')
            if line[first+1:last] in wanted:g.write(line);matched+=1
            rows+=1
            if rows%10000000==0:
                progress=dict(stage='extract_domains',rows=rows,matched_rows=matched)
                save(out/'status.json',progress);print(json.dumps(progress),flush=True)
    if rows!=config['expected_domain_rows'] or fingerprint(source)!=spec['source']:raise ValueError('Incomplete or changed domain table')
    partial.replace(target)
    result=dict(spec=spec,input_rows=rows,matched_rows=matched,output_sha256=sha(target));save(receipt,result);return result


def analyze(config,selected,out,extraction):
    domains=defaultdict(lambda:defaultdict(list));dedup=set()
    with (out/'selected_domains.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            accession,model=row['target'],row['model']
            if model not in selected['proteins'][accession]:continue
            d={k:int(row[k]) for k in ['target_length','target_start','target_end','envelope_start','envelope_end','model_start','model_end','model_length']}
            d.update(domain_score=float(row['domain_score']),independent_evalue=row['independent_evalue'])
            key=(accession,model,tuple(d.items()))
            if key in dedup:continue
            dedup.add(key);domains[accession][model].append(d)
    classifications=[];counts=defaultdict(Counter)
    for accession,models in sorted(selected['proteins'].items()):
        a,b=models;r=classify(a,b,domains[accession]);r.update(protein_id=accession,model_a=a,model_b=b)
        r['eligible_for_region_analysis']=r['status'] in ['overlapping_regions','separate_regions','boundary_ambiguous']
        classifications.append(r);counts[(a,b)][r['status']]+=1
    fields=['protein_id','model_a','model_b','status','eligible_for_region_analysis','target_length','aligned_overlap_aa','envelope_overlap_aa','aligned_overlap_fraction_shorter','model_a_alignment_intervals','model_b_alignment_intervals','model_a_envelope_intervals','model_b_envelope_intervals']
    for filename,eligible in [('proteins.tsv',True),('excluded.tsv',False)]:
        with (out/filename).open('w') as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
            for r in classifications:
                if r['eligible_for_region_analysis']==eligible:
                    w.writerow({k:json.dumps(r[k]) if isinstance(r[k],list) else r[k] for k in fields})
    statuses=['overlapping_regions','separate_regions','boundary_ambiguous','missing_domain_coordinates','inconsistent_target_lengths','invalid_coordinates']
    pair_rows=[]
    for p in selected['pairs']:
        row=dict(p);row.update({k:counts[(p['model_a'],p['model_b'])][k] for k in statuses})
        if sum(row[k] for k in statuses)!=row['selected']:raise ValueError('Pair classified counts mismatch')
        row['exhaustive']=row['selected']==row['population']
        row['eligible']=sum(row[k] for k in ['overlapping_regions','separate_regions','boundary_ambiguous'])
        row['excluded_no_usable_coordinates']=row['selected']-row['eligible']
        active=[k for k in statuses if row[k]]
        row['assessment']=active[0] if len(active)==1 else 'mixed'
        usable=[k for k in ['overlapping_regions','separate_regions','boundary_ambiguous'] if row[k]]
        row['assessment_usable']=('excluded_no_coordinates' if not usable else (usable[0] if len(usable)==1 else 'mixed'))
        pair_rows.append(row)
    with (out/'pairs.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(pair_rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(pair_rows)
    totals={k:sum(p[k] for p in pair_rows) for k in statuses}
    result=dict(status='classified',pair_count=len(pair_rows),proteins_analyzed=len(classifications),pair_population_proteins=sum(p['population'] for p in pair_rows),exhaustive=all(p['exhaustive'] for p in pair_rows),protein_classifications=totals,pair_classifications=dict(Counter(p['assessment'] for p in pair_rows)),pairs=pair_rows,
                graph_pairs=[dict(model_a=p['model_a'],model_b=p['model_b'],unique_proteins=p['overlapping_regions']) for p in pair_rows if p['overlapping_regions']],
                interpretation=dict(overlapping_regions='At least one aligned amino-acid position shared between models; all reported domains considered',separate_regions='No intersection of either aligned intervals or domain envelopes; fusion-compatible architecture, not proof of biological fusion or assembly error',boundary_ambiguous='Aligned intervals disjoint but envelopes overlap; not called fusion',missing_domain_coordinates='Excluded: at least one sequence-level model hit has no reported domain coordinates',graph='Counts only examined proteins with overlapping aligned regions; missing coordinates are excluded; no extrapolation from samples'),
                domain_extraction=extraction,configuration=config,
                outputs={name:dict(path=str(out/name),bytes=(out/name).stat().st_size,sha256=sha(out/name)) for name in ['selected.json','selected_domains.tsv','proteins.tsv','excluded.tsv','pairs.tsv']})
    result['eligible_region_proteins']=sum(r['eligible_for_region_analysis'] for r in classifications)
    result['excluded_no_usable_coordinates']=len(classifications)-result['eligible_region_proteins']
    result['pair_classifications_usable']=dict(Counter(p['assessment_usable'] for p in pair_rows))
    save(out/'summary.json',result);save(out/'status.json',dict(stage='classified',pairs=len(pair_rows),proteins=len(classifications),classifications=totals))
    print(json.dumps({k:result[k] for k in ['status','pair_count','proteins_analyzed','exhaustive','protein_classifications','pair_classifications']}),flush=True)
    return result


def run(config):
    start=time.monotonic();out=Path(config['output']);out.mkdir(parents=True,exist_ok=True)
    record=json.loads(Path(config['evidence']).read_text())['records'][config['evidence_key']]
    selected=select(config,record,out)
    print('Selected',len(selected['proteins']),'proteins from',len(selected['pairs']),'pairs',flush=True)
    extraction=extract(config,selected,out)
    result=analyze(config,selected,out,extraction)
    if 'graph' in config:
        settings=config['graph'];model=Path(settings['model'])
        if sha(model)!=record['model']['sha256']:raise ValueError('Graph model library differs from source scan')
        names=[line.split()[1] for line in model.read_text().splitlines() if line.startswith('NAME ')]
        partners=Counter();proteins=Counter()
        for row in result['graph_pairs']:
            for name in [row['model_a'],row['model_b']]:
                partners[name]+=1;proteins[name]+=row['unique_proteins']
        nodes=[dict(model=name,partners=partners[name],proteins=proteins[name]) for name in names]
        total=sum(row['unique_proteins'] for row in result['graph_pairs'])
        if total!=result['protein_classifications']['overlapping_regions']:raise ValueError('Filtered graph count mismatch')
        if total:
            spec=importlib.util.spec_from_file_location('pair_graph_renderer',settings['renderer'])
            renderer=importlib.util.module_from_spec(spec);spec.loader.exec_module(renderer)
            if settings.get('style') == 'clustered_heatmap':
                visualization = renderer.draw_region_heatmap(names,result['pairs'],Path(settings['png']),Path(settings['html']),
                    settings['title'],settings['linkage_method'],settings['distance_metric'])
            else:
                renderer.draw(nodes,result['graph_pairs'],total,Path(settings['png']),Path(settings['html']),title=settings['title'],scope_note=settings['scope_note'])
                visualization = dict(type='network')
            result['graph']=dict(nodes=nodes,edges=len(result['graph_pairs']),proteins=total,scope=settings['scope_note'],outputs={k:dict(path=settings[k],sha256=sha(settings[k])) for k in ['png','html']})
            result['graph']['visualization']=visualization
            if 'mixed_only' in settings:
                mixed_settings=settings['mixed_only']
                mixed=[p for p in result['pairs'] if p['assessment_usable']=='mixed']
                mixed_plot=renderer.draw_region_heatmap(names,mixed,Path(mixed_settings['png']),Path(mixed_settings['html']),
                    mixed_settings['title'],settings['linkage_method'],settings['distance_metric'])
                result['mixed_graph']=dict(pairs=len(mixed),
                    overlapping_examples=sum(p['overlapping_regions'] for p in mixed),
                    eligible_examples=sum(p['eligible'] for p in mixed),
                    visualization=mixed_plot,
                    outputs={k:dict(path=mixed_settings[k],sha256=sha(mixed_settings[k])) for k in ['png','html']})
        else:result['graph']=dict(nodes=nodes,edges=0,proteins=0,status='No overlapping aligned regions; no graph drawn')
    result['status']='complete';result['seconds']=time.monotonic()-start;save(out/'summary.json',result)
    save(out/'status.json',dict(stage='complete',pairs=result['pair_count'],proteins=result['proteins_analyzed'],classifications=result['protein_classifications']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
