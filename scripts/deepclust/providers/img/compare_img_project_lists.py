#!/usr/bin/env python3
"""Compare current public IMG datasets with identifiable DeepClust IMG project IDs."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from collections import Counter,defaultdict
import csv
import json
from pathlib import Path
import re
import sqlite3
import time

from scripts.deepclust.common.script_config import ArgumentParser,default_value
from scripts.deepclust.common.nucleotide_common import now,write_json


def write_tsv(path,names,rows):
    with path.open('w') as out:
        writer=csv.writer(out,delimiter='\t');writer.writerow(names);writer.writerows(rows)


def project_type_summary(deep, legacy, gold):
    """Count exact GOLD projects; keep composite-label candidates separate."""
    annotations={p:t or 'Unclassified' for p,t in gold.execute('select gold_id,type from analysis_projects')}
    projects=Counter();proteins=Counter();candidate_projects=defaultdict(set);candidate_rows=Counter()
    for project,count in deep.items():
        kind=annotations.get(project,'Unclassified');projects[kind]+=1;proteins[kind]+=count
    candidate_labels=0
    for label,count,*_ in legacy:
        match=re.fullmatch(r'(Ga\d+)J\d+',label)
        if not match:continue
        candidate_labels+=1
        kind=annotations.get(match[1],'Unclassified')
        candidate_projects[kind].add(match[1]);candidate_rows[kind]+=count
    return dict(exact_projects_by_type=dict(projects),exact_protein_rows_by_type=dict(proteins),
                composite_candidate_labels=candidate_labels,
                composite_candidate_projects_by_type={k:len(v) for k,v in candidate_projects.items()},
                composite_candidate_additional_projects_by_type={k:len(v-set(deep)) for k,v in candidate_projects.items()},
                composite_candidate_protein_rows_by_type=dict(candidate_rows),
                counting_unit='Distinct exact Ga analysis projects; protein rows are not deduplicated sequences.',
                candidate_policy='Composite Ga/J base IDs are candidate associations, excluded from exact-project totals; validate requested genes against IMG before mapping.')


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--deepclust-output',type=Path,required=True)
    parser.add_argument('--current-img-output',type=Path,required=True)
    parser.add_argument('--gold-db',type=Path,required=True)
    parser.add_argument('--expected-current-count-file',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--wait',action='store_true')
    parser.add_argument('--poll-seconds',type=float,default=default_value(__file__,'poll_seconds'))
    parser.add_argument('--max-wait-hours',type=float,default=default_value(__file__,'max_wait_hours'))
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True);deadline=time.monotonic()+args.max_wait_hours*3600
    write_json(args.output/'status.json',dict(status='validating_inputs',updated=now()))
    while True:
        sources=[]
        for root in [args.deepclust_output,args.current_img_output]:
            path=root/'status.json';sources.append(json.loads(path.read_text()) if path.exists() else {})
        if all(s.get('status')=='complete' for s in sources):break
        write_json(args.output/'status.json',dict(status='waiting_for_complete_inputs',updated=now(),
                   deepclust_status=sources[0].get('status'),current_img_status=sources[1].get('status')))
        if not args.wait or time.monotonic()>=deadline:raise SystemExit('Both catalogue inputs must be complete')
        time.sleep(args.poll_seconds)
    deep_status,current_status=sources
    if deep_status['rows_scanned']!=deep_status['input']['rows']:raise ValueError('Incomplete DeepClust row coverage')
    with (args.current_img_output/'current_img_genomes.tsv').open() as handle:current=list(csv.DictReader(handle,delimiter='\t'))
    taxa={row['img_taxon_id'] for row in current};count_receipt=json.loads(args.expected_current_count_file.read_text());expected=count_receipt.get('reported_final_count',count_receipt.get('genomes'))
    if len(current)!=len(taxa) or len(current)!=expected:raise ValueError('Current IMG export does not match the completed catalogue result count')
    by_project=defaultdict(list)
    for row in current:
        if row['project_id']:by_project[row['project_id']].append(row)
    db=sqlite3.connect((args.deepclust_output/'deepclust_img.sqlite').resolve().as_uri()+'?mode=ro',uri=True)
    deep={};unresolved=Counter();unresolved_rows=Counter();examples=defaultdict(list);legacy=[]
    for label,count in db.execute('SELECT label,protein_rows FROM projects'):
        if re.fullmatch(r'Ga\d+',label):deep[label]=count
        else:
            category='numeric_identifier_without_verified_project' if label.isdigit() else 'legacy_label_without_verified_GOLD_project'
            unresolved[category]+=1;unresolved_rows[category]+=count
            if len(examples[category])<10:examples[category].append(label)
            if not label.isdigit():legacy.append((label,count,category))
    gold=sqlite3.connect(args.gold_db.resolve().as_uri()+'?mode=ro',uri=True)
    annotations={project:(name,kind,taxon) for project,name,kind,taxon in gold.execute('SELECT gold_id,name,type,img_taxon_ids FROM analysis_projects') if project in deep}
    shared=set(deep)&set(by_project);old_only=set(deep)-set(by_project);new_only=set(by_project)-set(deep)
    names=['project_id','deepclust_protein_rows','current_img_taxon_ids','name','dataset_type','gold_img_taxon_ids']
    def deep_rows(ids):
        for project in sorted(ids):
            name,kind,gold_taxa=annotations.get(project,('','',''))
            present=by_project.get(project,[])
            if present:name=present[0]['name'];kind=present[0]['dataset_type']
            yield project,deep[project],';'.join(sorted(r['img_taxon_id'] for r in present)),name,kind,gold_taxa
    write_tsv(args.output/'deepclust_identified_img_projects.tsv',names,deep_rows(deep))
    write_tsv(args.output/'common_projects.tsv',names,deep_rows(shared))
    write_tsv(args.output/'deepclust_only_projects.tsv',names,deep_rows(old_only))
    write_tsv(args.output/'current_only_projects.tsv',['project_id','current_img_taxon_ids','name','dataset_type'],
              ((p,';'.join(sorted(r['img_taxon_id'] for r in by_project[p])),by_project[p][0]['name'],by_project[p][0]['dataset_type']) for p in sorted(new_only)))
    write_tsv(args.output/'deepclust_unresolved_legacy_labels.tsv',['native_label','protein_rows','status'],sorted(legacy))
    current_types=Counter(r['dataset_type'] for r in current)
    result=dict(status='complete',updated=now(),comparison_basis='Exact GOLD analysis-project identifiers (Ga IDs)',
                current_public_img_datasets=len(current),current_identifiable_projects=len(by_project),
                current_datasets_without_project=sum(not r['project_id'] for r in current),
                deepclust_identifiable_projects=len(deep),common_projects=len(shared),
                deepclust_only_projects=len(old_only),current_only_projects=len(new_only),
                deepclust_rows_scanned=deep_status['rows_scanned'],deepclust_img_protein_rows=deep_status['img_protein_rows'],
                identifiable_project_protein_rows=sum(deep.values()),
                unresolved_loc_protein_rows=deep_status['unmapped_loc_protein_rows'],
                unresolved_native_labels=dict(unresolved),unresolved_native_protein_rows=dict(unresolved_rows),
                unresolved_examples=dict(examples),current_datasets_by_type=dict(current_types),
                deepclust_project_types=project_type_summary(deep,legacy,gold),
                limitations=['Legacy/numeric/loc-only protein identifiers are not inferred to be genomes.',
                            'A current-only project has no identifiable Ga-ID match; unresolved protein provenance prevents claiming its proteins are absent from DeepClust.',
                            'A project absent from the current public catalogue is not automatically deleted or unavailable in the Data Portal.',
                            'A matching Ga ID does not establish identical assembly or annotation versions.'],
                sources=dict(deepclust=str(args.deepclust_output),current_img=str(args.current_img_output),gold=str(args.gold_db)))
    write_json(args.output/'summary.json',result);write_json(args.output/'status.json',result)
    report=f"Current public IMG datasets: {len(current):,}\nIdentifiable DeepClust IMG projects: {len(deep):,}\nCommon projects: {len(shared):,}\nDeepClust-only project IDs: {len(old_only):,}\nCurrent-only project IDs: {len(new_only):,}\n\nComparison uses exact GOLD analysis-project IDs.\n\n"+'\n'.join(result['limitations'])+'\n'
    (args.output/'README.txt').write_text(report);print(json.dumps({k:v for k,v in result.items() if k not in ['sources','limitations','current_datasets_by_type','unresolved_examples']}),flush=True)
    db.close();gold.close()


if __name__=='__main__':main()
