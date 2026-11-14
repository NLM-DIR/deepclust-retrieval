#!/usr/bin/env python3
"""Read saved DeepClust receipts and reconcile report counting units; no downloads."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess


def read(path):
    return json.loads(path.read_text())


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8<<20),b''):h.update(block)
    return h.hexdigest()


def multiplicities(histogram):
    if len(histogram)!=256:raise ValueError('Expected eight-bit mask histogram')
    result=Counter()
    for mask,count in enumerate(histogram):result[mask.bit_count()]+=count
    return {str(k):result[k] for k in range(9)}


def rows(path):
    with path.open() as f:yield from csv.DictReader(f,delimiter='\t')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['search','hash-run','nr-run','ipg','img-cache','img-inventory','repo','output']:
        ap.add_argument('--'+name,type=Path,required=True)
    a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    b=a.search/'nucleotide_by_db';result={'audited_at':datetime.now(timezone.utc).isoformat()}
    hist=read(a.nr_run/'matched_input_masks.summary.json');mult=multiplicities(hist['mask_histogram'])
    result['category_multiplicity']={'including_Unclassified':True,'histogram':mult,'found':sum(v for k,v in mult.items() if int(k)>0),'multicategory':sum(v for k,v in mult.items() if int(k)>1),'category_memberships':sum(int(k)*v for k,v in mult.items()),'excess_memberships':sum((int(k)-1)*v for k,v in mult.items() if int(k)>1),'mask_histogram':hist['mask_histogram']}
    receipt=read(a.hash_run/'results/hash_chunks.receipts.json');rr=rg=0
    for chunk in receipt['chunks']:
        if chunk['rowgroups'][0]!=rg or chunk['source_row_start']!=rr or chunk['A20']['bytes']!=32*chunk['rows']:raise ValueError('Hash chunk accounting mismatch')
        rg=chunk['rowgroups'][1];rr+=chunk['rows']
    result['DeepClust_hash_coverage']={'completed_chunks':len(receipt['chunks']),'rowgroups_contiguously_covered':rg,'rows_hashed':rr,'rejected_rows':0,'basis':'All contiguous chunk receipts have 32-byte digest per row; native worker aborts chunk on invalid input; no skip/quarantine branch','raw_chunks_retained':not receipt['binary_files_pruned']}
    ipg=read(a.ipg/'manifest.json');result['IPG_provenance']={k:v for k,v in ipg.items() if k not in ['inputs','per_file_rows']}
    result['IPG_provenance']['source_dump_files']=len(ipg['inputs'])
    result['IPG_provenance'].update(source_query='SELECT hash FROM ipg_storage.ipg_info WHERE token(hash) > :start AND token(hash) <= :end',release_date='Not recorded; conversion dates are not a biological release date',sequence_normalization_compatibility='Unverified; upstream digests were copied without protein sequences',inclusion_criteria='All rows selected from ipg_storage.ipg_info across token partitions; upstream biological eligibility not recorded')
    result['IPG_index']=read(a.ipg/'exact_index_v1/manifest.json')
    search=read(a.search/'manifest.json');hits=list(csv.reader((a.search/'diamond.tsv').open(),delimiter='\t'));subjects=Counter(r[1] for r in hits);expanded=read(a.search/'diamond.full_clusters.tsv.json')
    duplicate=[{'subject':s,'alignment_rows':c,'cluster_size':expanded['cluster_sizes'][s],'extra_expanded_rows':(c-1)*expanded['cluster_sizes'][s]} for s,c in subjects.items() if c>1]
    query=(a.search/'query.faa').read_text();seq=''.join(line.strip() for line in query.splitlines() if not line.startswith('>'))
    result['example_search']={'manifest':search,'query_fasta_sha256':sha(a.search/'query.faa'),'query_header':query.splitlines()[0],'query_length':len(seq),'engine_command':read(a.search/'shard_00/complete.json')['command'],'expansion':{k:v for k,v in expanded.items() if k!='cluster_sizes'},'repeated_subjects':duplicate,'extra_expanded_rows_explained':sum(x['extra_expanded_rows'] for x in duplicate)}
    if result['example_search']['extra_expanded_rows_explained']!=expanded['output_rows']-expanded['unique_proteins']:raise ValueError('Expansion multiplicity does not reconcile')
    shared={r['member_id'] for r in rows(b/'jgi/shared_cache_extract_20261107/protein_to_contig.tsv') if r['img_status']=='found'}
    vrrows=list(rows(b/'imgvr/resolved_20261107/protein_to_nucleotide.tsv'))
    exact={r['member_id'] for r in vrrows if r['imgvr_exported']=='1' and r['imgvr_identifier_class'] in ['Ga','numeric'] and r['imgvr_taxon_ambiguous']=='0' and r['imgvr_contig_ambiguous']=='0'}
    full={r['member_id'] for r in vrrows if r['member_id'] in exact and r['imgvr_exported']=='1' and r['imgvr_sequence_kind']=='full_viral_contig'}
    host={r['member_id'] for r in rows(b/'imgvr/resolved_20261107/host_scaffolds/protein_to_contig.tsv') if r['img_status']=='found' and r['member_id'] in exact}
    result['IMG_frozen_verified_union']={'scope':'Shared-cache extraction 2026-11-07 plus exact-ID IMG/VR extraction; legacy candidates excluded; nucleotide record checks, not AA validation','shared':len(shared),'IMGVR_exact':len(exact),'overlap':len(shared&exact),'host_fallback_additional_to_shared':len(host-shared),'any_nucleotide_proteins':len(shared|exact|host),'full_original_scaffold_proteins':len(shared|full|host),'viral_region_only_proteins':len(exact-(shared|full|host)),'IMGVR_AA_validation':False,'IMGVR_taxon_ambiguous_exact_exports':sum(r['imgvr_taxon_ambiguous']!='0' for r in vrrows if r['member_id'] in exact)}
    # Audit current indexed eligibility without fetching/revalidating sequence objects.
    import sys
    from scripts.deepclust.common.nucleotide_common import jgi_native,jgi_project
    requested={r['protein_id'] for r in rows(b/'jgi/proteins.tsv')}
    c=sqlite3.connect((a.img_cache/'cache.sqlite').resolve().as_uri()+'?mode=ro',uri=True);c.execute('BEGIN')
    aliases=dict(c.execute('select alias,project_key from aliases'));projects={r[0] for r in c.execute('select project_key from projects')};indexed={r[0] for r in c.execute("select distinct project_key from indexes where status='complete'")}
    query='''SELECT 1 FROM genes g JOIN sequences s ON s.project_key=g.project_key AND s.nucleotide_version=g.nucleotide_version AND s.contig_id=g.contig_id JOIN files f ON f.version_key=g.nucleotide_version WHERE g.project_key=? AND g.gene_id=? AND f.state='complete' AND EXISTS(SELECT 1 FROM indexes i WHERE i.project_key=g.project_key AND i.nucleotide_version=g.nucleotide_version AND i.status='complete') LIMIT 1'''
    statuses=Counter();byproject=Counter();sets={};found=set()
    for protein in requested:
        native=jgi_native(protein);project=jgi_project(protein) if '_' in native and not native.startswith('loc_') else None;key=aliases.get(project,project if project in projects else None)
        if not project:status='project_required'
        elif key is None:status='project_not_cached'
        elif key not in indexed:status='project_version_not_indexed'
        elif c.execute(query,(key,native)).fetchone():status='indexed_relation_available';found.add(protein)
        else:status='gene_not_in_cached_index'
        statuses[status]+=1;byproject[(project or '',key or '',status)]+=1;sets[protein]=status
    result['IMG_current_index_eligibility']={'requested':len(requested),'statuses':dict(statuses),'indexed_projects':len(indexed),'index_versions':c.execute("select count(*) from indexes where status='complete'").fetchone()[0],'index_last_update_epoch':c.execute('select max(updated) from indexes').fetchone()[0],'new_indexed_eligible_since_frozen':len(found-shared),'scope':'Read-only exact gene/contig/file/index relation; new eligible sequences have not been re-extracted or AA-validated in this audit','current_eligible_plus_IMGVR_any':len(found|exact|host),'current_eligible_plus_IMGVR_full':len(found|full|host),'current_eligible_plus_IMGVR_region_only':len(exact-(found|full|host))}
    with (a.output/'IMG_current_status_by_project.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['project_label','cache_key','status','unique_proteins']);w.writerows((*k,v) for k,v in sorted(byproject.items()))
    q=sqlite3.connect((a.img_cache/'restoration_queue.sqlite').resolve().as_uri()+'?mode=ro',uri=True)
    result['IMG_current_index_eligibility']['restoration_queue_states']=dict(q.execute('select state,count(*) from files group by state'))
    result['IMG_current_index_eligibility']['project_status_counts']={s:sum(1 for k in byproject if k[2]==s) for s in statuses}
    inventory={r['project']:r for r in rows(a.img_inventory)}
    discovery=Counter();discovery_projects=Counter()
    for (project,key,status),number in byproject.items():
        if status=='project_not_cached':
            state=inventory.get(project,{}).get('status','not_in_dated_inventory');discovery[state]+=number;discovery_projects[state]+=1
    result['IMG_current_index_eligibility']['uncached_projects_dated_discovery']={'source':str(a.img_inventory),'scope':'Dated file-discovery evidence, not current provider readiness','protein_counts':dict(discovery),'project_counts':dict(discovery_projects)}
    result['provider_task_outcomes']={}
    for provider in ['nr','jgi','mgnify','agnostos','metaclust','mgv','gpd','metaeuk','topaz','novh3ahu','nov2m07a','src','merc']:
        db=b/provider/'state.sqlite'
        if not db.exists():continue
        conn=sqlite3.connect(db.resolve().as_uri()+'?mode=ro',uri=True)
        try:
            counts=dict(conn.execute('select status,count(*) from tasks group by status'));kinds=Counter();methods=Counter();records=0
            for (value,) in conn.execute("select records from tasks where records is not null"):
                for r in json.loads(value):kinds[r.get('sequence_kind','unspecified')]+=1;methods[r.get('evidence','unspecified')]+=1;records+=1
            result['provider_task_outcomes'][provider]={'task_statuses':counts,'protein_record_links':records,'record_kind_link_counts':dict(kinds),'mapping_evidence_link_counts':dict(methods)}
        except sqlite3.OperationalError as error:result['provider_task_outcomes'][provider]={'audit_error':str(error)}
    result['repository_at_audit']={'commit':subprocess.check_output(['git','-C',str(a.repo),'rev-parse','HEAD'],text=True).strip(),'evidence_sha256':sha(a.repo/'data/project-evidence.json'),'pdf_sha256':sha(a.repo/'reports/project_report.pdf')}
    (a.output/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ['example_search','IPG_provenance','IPG_index','category_multiplicity','provider_task_outcomes']},indent=2))


if __name__=='__main__':main()
