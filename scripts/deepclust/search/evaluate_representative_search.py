#!/usr/bin/env python3
"""Evaluate one query's representative expansion against its completed full search.

Reuse validated searches and optional mapping/duplicate receipts. Diagnose every
missed cluster using seeded and exhaustive DIAMOND alignments of its representative.
All experiment settings and paths are supplied by external JSON configuration.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import collections
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import statistics
import subprocess
import sys
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume, rows, sha, write_tsv


def save(path, data):
    path.write_text(json.dumps(data, indent=2)+'\n')


def command(argv, log):
    with open(log, 'w') as f:
        subprocess.run([str(a) for a in argv], stdout=f, stderr=subprocess.STDOUT, check=True)


def inspect_volume(task):
    prefix, wanted = task
    v = Volume(prefix); found = []
    try:
        first, last = v.title(0), v.title(v.count-1)
        for accession in wanted:
            if first <= accession <= last:
                oid = v.find(accession)
                if oid is not None:
                    found.append(dict(accession=accession, source_volume=prefix, oid=oid,
                                      sequence=v.sequence(oid)))
    finally:
        v.close()
    return found


def best_rows(path, columns):
    with open(path) as f:
        raw = list(csv.DictReader(f, fieldnames=columns, delimiter='\t'))
    result = {}
    for r in raw:
        a = r['sseqid']
        if a not in result or (float(r['bitscore']),-float(r['evalue'])) > (float(result[a]['bitscore']),-float(result[a]['evalue'])):
            result[a] = r
    return result


def diagnosis(seeded, exhaustive, cutoff):
    if seeded is not None and float(seeded['evalue']) <= cutoff:
        return 'subset_seeded_replay_passes_original_cutoff'
    if exhaustive is None:
        return 'no_exhaustive_alignment_reported'
    if float(exhaustive['evalue']) <= cutoff:
        return 'exhaustive_passes_but_seeded_replay_misses'
    return 'exhaustive_representative_fails_original_cutoff'


def distribution(data):
    return {field:dict(min=min(float(r[field]) for r in data),
                       median=statistics.median(float(r[field]) for r in data),
                       max=max(float(r[field]) for r in data))
            for field in ('bitscore','evalue','pident','qcovhsp','scovhsp')} if data else {}


def coverage_curve(hits, expanded, thresholds):
    result = []
    for cutoff in thresholds:
        chosen = {r['sseqid'] for r in hits if float(r['evalue']) <= cutoff}
        common = chosen & expanded
        result.append(dict(full_search_evalue_cutoff=cutoff,direct_hits=len(chosen),
                           recovered=len(common),missed=len(chosen-common),
                           coverage_percent=100*len(common)/len(chosen) if chosen else None))
    return result


def relaxation_projection(diagnostics, original_cutoff):
    """Evaluate measured representative scores; never launch a relaxed search.

    E-values are rounded tool output. Projections from a permissive seeded run
    do not guarantee the same hits at a stricter operational cutoff.
    """
    exhaustive='exhaustive_representative_space_evalue';seeded='seeded_permissive_evalue'
    observed=[r for r in diagnostics if r.get(exhaustive)]
    unresolved=[r for r in diagnostics if not r.get(seeded)]
    thresholds=sorted({original_cutoff}|{float(r[k]) for r in diagnostics for k in (exhaustive,seeded) if r.get(k)})
    curve=[]
    for threshold in thresholds:
        ex=[r for r in diagnostics if r.get(exhaustive) and float(r[exhaustive])<=threshold]
        se=[r for r in diagnostics if r.get(seeded) and float(r[seeded])<=threshold]
        curve.append(dict(representative_cutoff=threshold,exhaustive_clusters=len(ex),
                          exhaustive_missing_members_covered=sum(int(r['missed_direct_members']) for r in ex),
                          seeded_clusters=len(se),seeded_missing_members_covered=sum(int(r['missed_direct_members']) for r in se)))
    return dict(required_maximum_reported_exhaustive_evalue=max((float(r[exhaustive]) for r in observed),default=None),
                representatives_without_permissive_seeded_hit=len(unresolved),
                missing_members_without_permissive_seeded_representative=sum(int(r['missed_direct_members']) for r in unresolved),
                curve=curve,
                interpretation='Projection from measured, rounded diagnostic scores for known missed clusters; not a new whole-database search. Seeded heuristic/context effects and extra member-level hits prevent claiming exact equivalence from an E-value cutoff alone.')


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--config',required=True)
    ap.add_argument('--rerun',action='store_true',help='Repeat the small audit, preserving the previous completion receipt')
    args=ap.parse_args(); config=json.loads(Path(args.config).read_text()); start=time.time()
    out=Path(config['output']);out.mkdir(exist_ok=True)
    if (out/'complete.json').exists() and args.rerun:
        (out/'complete.json').replace(out/'previous_complete.json')
    if (out/'complete.json').exists():
        old=json.loads((out/'complete.json').read_text())
        if old['config_sha256'] != sha(args.config):raise RuntimeError('Configuration changed since completion')
        if old['script_sha256']!=sha(__file__):raise RuntimeError('Evaluation script changed; use --rerun')
        for key,digest in old['input_sha256'].items():
            if sha(config[key])!=digest:raise RuntimeError('Completed input checksum mismatch: '+key)
        for key in ('mapping_receipt','duplicate_receipt'):
            if sha(old[key])!=old[key+'_sha256']:raise RuntimeError('Dependency receipt changed: '+key)
        if old.get('member_refinement'):
            ref=old['member_refinement']
            if sha(ref['completion_receipt'])!=ref['completion_receipt_sha256']:raise RuntimeError('Member refinement receipt changed')
            child=json.loads(Path(ref['completion_receipt']).read_text())
            for name,digest in child['output_sha256'].items():
                if sha(Path(child['config']['output'])/name)!=digest:raise RuntimeError('Refinement output changed: '+name)
        for path,digest in old['helper_sha256'].items():
            if sha(path)!=digest:raise RuntimeError('Helper changed; use --rerun: '+path)
        for name,digest in old['output_sha256'].items():
            if sha(out/name)!=digest:raise RuntimeError('Completed output checksum mismatch: '+name)
        print('Validated existing completion: '+str(out/'complete.json'));return
    script_dir=Path(__file__).resolve().parent
    direct=rows(config['direct_hits']); representative=rows(config['representative_hits'])
    if not direct:raise ValueError('A nonempty full-search reference is required')
    expansion=rows(config['expansion'])
    dm=json.loads(Path(config['direct_manifest']).read_text())
    rm=json.loads(Path(config['representative_manifest']).read_text())
    if dm['query_sha256'] != rm['query_sha256'] or sha(config['query'])!=dm['query_sha256']:
        raise ValueError('Query fingerprints differ')
    for key in ('sensitivity','evalue','max_target_seqs','max_hsps','block_size','index_chunks'):
        if dm['search_settings'][key]!=rm['search_settings'][key]:raise ValueError('Search settings differ: '+key)
    if dm['diamond_version']!=rm['diamond_version']:raise ValueError('Search engine versions differ')
    current_version=subprocess.check_output([config['diamond'],'version'],text=True).strip()
    if current_version!=rm['diamond_version']:raise ValueError('Installed DIAMOND version differs from original search')
    queries={r['qseqid'] for r in direct+representative+expansion}
    if len(queries)!=1:raise ValueError('Evaluate one query at a time')
    if len({r['sseqid'] for r in direct})!=len(direct):raise ValueError('Multiple direct HSPs per subject require an explicit aggregation policy')
    selected={r['sseqid'] for r in representative}
    if selected!={r['cluster_id'] for r in expansion}:raise ValueError('Expansion does not cover exactly the selected clusters')
    expanded={r['member_id'] for r in expansion};direct_ids={r['sseqid'] for r in direct}
    direct_only=direct_ids-expanded
    print(json.dumps(dict(stage='validated_inputs',direct_hits=len(direct_ids),direct_only=len(direct_only))),flush=True)
    if config.get('mapping_summary'):
        mapping_summary=Path(config['mapping_summary'])
    else:
        ids=out/'direct_only_ids.txt';ids.write_text(''.join(a+'\n' for a in sorted(direct_only)))
        mapping_summary=out/'accession_mapping.summary.json'
        mc=dict(index_directory=config['accession_index'],ids=str(ids),output=str(out/'accession_mapping.tsv'),
                summary=str(mapping_summary),workers=config['workers'],source_expansion=config['expansion'],direct_hits=config['direct_hits'])
        save(out/'mapping_config.json',mc)
        command([config['index_python'],script_dir/'compare_direct_only_accessions.py','--config',out/'mapping_config.json'],out/'mapping.log')
    mapping_receipt=json.loads(mapping_summary.read_text());mapping_path=Path(mapping_receipt['output'])
    if mapping_receipt['status']!='complete' or sha(mapping_path)!=mapping_receipt['output_sha256']:
        raise ValueError('Invalid mapping completion receipt')
    mapping=rows(mapping_path)
    if {r['sseqid'] for r in mapping}!=direct_only:raise ValueError('Mapping accession population differs')
    original={r['sseqid']:r for r in direct}
    for r in mapping:
        if any(r[k]!=original[r['sseqid']][k] for k in direct[0]):raise ValueError('Mapping hit columns differ')
    if config.get('duplicate_summary'):
        duplicate_summary=Path(config['duplicate_summary'])
    else:
        dupout=out/'sequence_duplicates'
        dc=dict(direct_hits=config['direct_hits'],source_expansion=config['expansion'],manifest=config['direct_manifest'],
                run=config['direct_run'],direct_only_mapping=str(mapping_path),output=str(dupout),
                workers=config['workers'],progress_every_volumes=config['progress_every_volumes'])
        save(out/'duplicate_config.json',dc)
        command([sys.executable,script_dir/'compare_hit_sequence_duplicates.py','--config',out/'duplicate_config.json'],out/'duplicates.log')
        duplicate_summary=dupout/'summary.json'
    dup=json.loads(duplicate_summary.read_text());dupout=Path(dup['config']['output'])
    if dup['status']!='complete':raise ValueError('Duplicate validation incomplete')
    for key,path in [('direct_hits',config['direct_hits']),('source_expansion',config['expansion']),('direct_only_mapping',mapping_path),('manifest',config['direct_manifest'])]:
        if dup['input_sha256'][key]!=sha(path):raise ValueError('Duplicate validation input differs: '+key)
    for name,digest in dup['output_sha256'].items():
        if sha(dupout/name)!=digest:raise ValueError('Duplicate output checksum mismatch: '+name)
    collapsed=rows(dupout/'direct_hits_sequence_collapsed.tsv')
    remaining=[r for r in collapsed if r['sseqid'] not in expanded]
    membership=collections.defaultdict(set)
    for r in mapping:
        if r['cluster_id']:membership[r['sseqid']].add(r['cluster_id'])
    cluster_hits=collections.defaultdict(list)
    for r in remaining:
        for c in membership[r['sseqid']]:cluster_hits[c].append(r)
    requested=sorted(cluster_hits)
    found=[]
    with ProcessPoolExecutor(max_workers=config['workers']) as pool:
        for batch in pool.map(inspect_volume,[(v['prefix'],requested) for v in rm['volumes']]):found.extend(batch)
    if len({r['accession'] for r in found})!=len(found):raise ValueError('Ambiguous representative database accession')
    found.sort(key=lambda r:r['accession']);present={r['accession']:r for r in found}
    unresolved=sorted(set(requested)-set(present))
    save(out/'representative_sequences.json',found)
    fasta=out/'representatives.faa';fasta.write_text(''.join('>'+r['accession']+'\n'+r['sequence']+'\n' for r in found))
    print(json.dumps(dict(stage='representatives_extracted',requested=len(requested),found=len(found),unresolved=len(unresolved))),flush=True)
    database=out/'representatives'
    if found:
        command([config['makeblastdb'],'-in',fasta,'-dbtype','prot','-blastdb_version','4','-out',database],out/'makeblastdb.log')
    columns=dm['columns']+['score','qseq_gapped','sseq_gapped']
    cutoff=rm['search_settings']['evalue'];settings=rm['search_settings'];commands={};best={}
    modes=[('seeded_original_cutoff',False,cutoff,rm['full_database_letters']),
           ('seeded_permissive',False,config['diagnostic_evalue'],rm['full_database_letters']),
           ('exhaustive_representative_space',True,config['diagnostic_evalue'],rm['full_database_letters']),
           ('exhaustive_full_space',True,config['diagnostic_evalue'],dm['full_database_letters'])]
    for name,swipe,evalue,dbsize in modes:
        target=out/(name+'.tsv')
        if not found:
            target.write_text('');best[name]={}
            write_tsv(out/(name+'.with_headers.tsv'),columns,[])
            continue
        cmd=[config['diamond'],'blastp','--query',config['query'],'--db',str(database),'--threads',str(config['threads']),
             '--'+settings['sensitivity'],'--evalue',str(evalue),'--max-target-seqs',str(settings['max_target_seqs']),
             '--max-hsps',str(settings['max_hsps']),'--block-size',str(settings['block_size']),
             '--index-chunks',str(settings['index_chunks']),'--dbsize',str(dbsize),
             '--out',str(target),'--outfmt','6']+columns
        cmd += ['--swipe'] if swipe else ['--algo',str(config['seed_algorithm'])]
        command(cmd,out/(name+'.log'));commands[name]=cmd;best[name]=best_rows(target,columns)
        write_tsv(out/(name+'.with_headers.tsv'),columns,rows_with_columns(target,columns))
        print(json.dumps(dict(stage=name,reported_representatives=len(best[name]))),flush=True)
    diagnostics=[]
    for c,rs in sorted(cluster_hits.items(),key=lambda kv:(-len(kv[1]),kv[0])):
        member=max(rs,key=lambda r:float(r['bitscore']))
        item=dict(cluster_representative=c,missed_direct_members=len(rs),representative_present=int(c in present),
                  representative_length=len(present[c]['sequence']) if c in present else '',
                  best_member_accession=member['sseqid'],best_member_bitscore=member['bitscore'],
                  best_member_evalue_full_space=member['evalue'],best_member_query_coverage=member['qcovhsp'],
                  diagnosis=diagnosis(best['seeded_original_cutoff'].get(c),best['exhaustive_representative_space'].get(c),cutoff) if c in present else 'representative_lookup_unresolved')
        for name in best:
            hit=best[name].get(c,{})
            for field in ('bitscore','score','evalue','pident','qstart','qend','sstart','send','qcovhsp','scovhsp'):
                item[name+'_'+field]=hit.get(field,'')
        diagnostics.append(item)
    if diagnostics:write_tsv(out/'missed_cluster_diagnostics.tsv',list(diagnostics[0]),diagnostics)
    curve=coverage_curve(collapsed,expanded,config['confidence_cutoffs'])
    write_tsv(out/'coverage_by_direct_hit_confidence.tsv',list(curve[0]),curve)
    category=collections.Counter();weighted=collections.Counter()
    for r in diagnostics:category[r['diagnosis']]+=1;weighted[r['diagnosis']]+=r['missed_direct_members']
    rep_timing=json.loads(Path(config['representative_search_summary']).read_text())
    full_timing=json.loads(Path(config['direct_search_summary']).read_text())
    expansion_timing=json.loads(Path(config['expansion_summary']).read_text())
    refinement=None
    if config.get('refine_members'):
        refinement_dir=out/'member_refinement';refinement_dir.mkdir(exist_ok=True)
        rc={k:v for k,v in config.items() if k!='refine_members'}
        rc.update(output=str(refinement_dir),duplicate_summary=str(duplicate_summary))
        save(refinement_dir/'config.json',rc)
        command([sys.executable,script_dir/'refine_expanded_hits.py','--config',refinement_dir/'config.json'],out/'member_refinement.log')
        receipt=refinement_dir/'complete.json';refined=json.loads(receipt.read_text())
        extras={r['sseqid'] for r in rows(refinement_dir/'filtered_only_hits.tsv')}
        extra_found=[]
        if extras:
            with ProcessPoolExecutor(max_workers=config['workers']) as pool:
                for batch in pool.map(inspect_volume,[(v['prefix'],sorted(extras)) for v in dm['volumes']]):extra_found.extend(batch)
        expected={r['member_id']:r['member_sequence'] for r in expansion if r['member_id'] in extras}
        matches=set();different=set();presence=[]
        for r in extra_found:
            identical=r['sequence']==expected[r['accession']]
            (matches if identical else different).add(r['accession'])
            presence.append(dict(accession=r['accession'],source_volume=r['source_volume'],oid=r['oid'],
                                 full_sequence_matches_expanded=int(identical)))
        extra_unresolved=sorted(extras-matches-different)
        save(out/'filtered_only_database_presence.json',dict(requested=len(extras),identical_in_full_database=len(matches),
                    differing_sequence_accessions=sorted(different),unresolved=extra_unresolved,records=presence,
                    interpretation='Exact title and full-sequence checks. Failed ordered-title lookup is unresolved, not proof of absence.'))
        refinement={k:refined[k] for k in ('sequence_metrics','expanded_accessions','expanded_unique_sequences','original_full_accessions',
                    'filtered_accessions','filtered_alignment_rows','full_accession_duplicates','shared_accessions',
                    'full_only_accessions','filtered_only_accessions','candidate_extra_sequences','mixed_clusters','representative_cutoff_tradeoff')}
        refinement.update(completion_receipt=str(receipt),completion_receipt_sha256=sha(receipt),
                          filtered_only_accessions_identical_in_full_database=len(matches),
                          filtered_only_accessions_differing_in_full_database=sorted(different),
                          filtered_only_accessions_database_lookup_unresolved=extra_unresolved)
        print(json.dumps(dict(stage='member_refinement_complete',metrics=refinement)),flush=True)
    common=direct_ids&expanded;collapsed_ids={r['sseqid'] for r in collapsed}
    result=dict(status='complete' if not unresolved else 'complete_with_unresolved_representative_lookups',query=next(iter(queries)),
                direct_accessions=len(direct_ids),expanded_accessions=len(expanded),common_accessions=len(common),
                original_direct_only=len(direct_only),original_coverage_percent=100*len(common)/len(direct_ids),
                confirmed_duplicate_rows_removed=len(direct_ids)-len(collapsed_ids),
                collapsed_direct_hits=len(collapsed_ids),collapsed_recovered=len(collapsed_ids&expanded),
                collapsed_missing=len(collapsed_ids-expanded),collapsed_coverage_percent=100*len(collapsed_ids&expanded)/len(collapsed_ids),
                expansion_only_accessions=len(expanded-direct_ids),expansion_direct_support_percent=100*len(common)/len(expanded),
                expanded_candidates_per_direct_supported_accession=len(expanded)/len(common) if common else None,
                missed_clusters=len(requested),representatives_present=len(present),unresolved_representatives=unresolved,
                missed_members_that_are_their_own_representatives=sum(a in cs for a,cs in membership.items()),
                diagnostic_clusters_by_reason=dict(category),diagnostic_members_by_reason=dict(weighted),
                representative_relaxation_projection=relaxation_projection(diagnostics,cutoff),
                remaining_score_distribution=distribution(remaining),coverage_by_direct_hit_confidence=curve,
                original_representative_search_seconds=rep_timing['wall_seconds_including_queue'],
                original_expansion_seconds=expansion_timing['elapsed_seconds'],
                original_full_search_seconds=full_timing.get('wall_seconds_including_queue'),
                wall_time_ratio=(full_timing['wall_seconds_including_queue']/(rep_timing['wall_seconds_including_queue']+expansion_timing['elapsed_seconds'])) if full_timing.get('wall_seconds_including_queue') is not None else None,
                full_search_timing_scope=('single recorded search' if full_timing.get('wall_seconds_including_queue') is not None else 'No single wall-time benchmark: merged result combines original shards and later replays.'),
                search_spaces=dict(representatives=rm['full_database_letters'],full=dm['full_database_letters']),
                diagnostic_commands=commands,diagnostic_columns=columns,
                limitations=['Single-query empirical comparison, not general sensitivity or biological ground truth.',
                 'Duplicate correction is limited to exact-statistic candidates validated by full sequence.',
                 'Confidence curve tightens direct-hit thresholds while keeping the original representative expansion fixed.',
                 'Original searches use different database sizes; diagnostic runs retain each original search space.',
                 'Reduced-database seeded replay can change heuristics or context; a newly recovered representative is not automatically an original pipeline error.',
                 'Exhaustive DIAMOND bypasses seed selection; its reported scores use the same default scoring and masking configuration.',
                 'Wall-time ratio includes queue effects; duplicate/diagnostic audit time is excluded.'],
                config=config,config_sha256=sha(args.config),script_sha256=sha(__file__),
                member_refinement=refinement,
                helper_sha256={str(script_dir/name):sha(script_dir/name) for name in ('compare_hit_sequence_duplicates.py','compare_direct_only_accessions.py','refine_expanded_hits.py')},
                diamond_version=current_version,
                input_sha256={k:sha(config[k]) for k in ('query','direct_hits','representative_hits','expansion','direct_manifest','representative_manifest','direct_search_summary','representative_search_summary','expansion_summary')},
                mapping_receipt=str(mapping_summary),mapping_receipt_sha256=sha(mapping_summary),
                duplicate_receipt=str(duplicate_summary),duplicate_receipt_sha256=sha(duplicate_summary),
                elapsed_seconds=time.time()-start)
    result['output_sha256']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name not in ('complete.json','config.json','run.log')}
    save(out/'complete.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('config','diagnostic_commands','input_sha256','output_sha256','limitations','diagnostic_columns')},indent=2),flush=True)


def rows_with_columns(path, columns):
    with open(path) as f:return list(csv.DictReader(f,fieldnames=columns,delimiter='\t'))


if __name__=='__main__':main()
