#!/usr/bin/env python3
"""Score every expanded member at the full-search cutoff and compare both sides.

Comparison uses complete unnormalized amino-acid strings, with source accession
aliases retained. Original searches and expansion are never overwritten.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import subprocess
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import extract, rows, sha, write_tsv


def save(path, value):
    path.write_text(json.dumps(value,indent=2)+'\n')


def run(argv, log):
    with open(log,'w') as f:
        subprocess.run([str(x) for x in argv],stdout=f,stderr=subprocess.STDOUT,check=True)


def compare_sequences(full, filtered, candidates):
    """All inputs are sets of literal complete amino-acid strings."""
    common=full&filtered
    return dict(full_unique_sequences=len(full),filtered_unique_sequences=len(filtered),
                common_sequences=len(common),full_only_sequences=len(full-filtered),
                filtered_only_sequences=len(filtered-full),
                full_only_outside_expanded_candidates=len((full-filtered)-candidates),
                full_only_inside_expanded_candidates=len((full-filtered)&candidates),
                candidate_stage_maximum_recovery_percent=100*len(full&candidates)/len(full) if full else None,
                recovery_percent=100*len(common)/len(full) if full else None,
                agreement_among_filtered_percent=100*len(common)/len(filtered) if filtered else None,
                jaccard_percent=100*len(common)/len(full|filtered) if full|filtered else None,
                identical_sequence_sets=full==filtered)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--config',required=True)
    a=ap.parse_args();c=json.loads(Path(a.config).read_text());start=time.time()
    out=Path(c['output']);out.mkdir(exist_ok=True)
    inputs={k:sha(c[k]) for k in ('query','direct_hits','expansion','direct_manifest','representative_hits','representative_manifest','duplicate_summary')}
    helper=Path(__file__).with_name('compare_hit_sequence_duplicates.py')
    if (out/'complete.json').exists():
        old=json.loads((out/'complete.json').read_text())
        if old['config_sha256']!=sha(a.config) or old['input_sha256']!=inputs or old['script_sha256']!=sha(__file__) or old['helper_sha256']!=sha(helper):
            raise ValueError('Completed refinement inputs or code changed')
        for name,digest in old['output_sha256'].items():
            if sha(out/name)!=digest:raise ValueError('Completed refinement output changed: '+name)
        print('Validated existing refinement: '+str(out/'complete.json'));return
    dm=json.loads(Path(c['direct_manifest']).read_text());rm=json.loads(Path(c['representative_manifest']).read_text())
    if inputs['query']!=dm['query_sha256'] or inputs['query']!=rm['query_sha256']:raise ValueError('Query mismatch')
    version=subprocess.check_output([c['diamond'],'version'],text=True).strip()
    if version!=dm['diamond_version'] or version!=rm['diamond_version']:raise ValueError('DIAMOND version mismatch')
    direct=rows(c['direct_hits']); expansion=rows(c['expansion']);reps=rows(c['representative_hits'])
    if len({r['qseqid'] for r in direct+expansion+reps})!=1:raise ValueError('One query is required')
    if len({r['sseqid'] for r in direct})!=len(direct):raise ValueError('Explicit aggregation is required for multiple direct HSPs per subject')
    lengths={r['sseqid']:int(r['slen']) for r in direct};settings=dm['search_settings'];cutoff=settings['evalue']
    expanded={};member_clusters=collections.defaultdict(set)
    for r in expansion:
        identifier,sequence=r['member_id'],r['member_sequence']
        if identifier in expanded and expanded[identifier]!=sequence:raise ValueError('Conflicting member sequences')
        expanded[identifier]=sequence;member_clusters[identifier].add(r['cluster_id'])
    selected={r['sseqid'] for r in reps}
    if selected!={cl for cs in member_clusters.values() for cl in cs}:raise ValueError('Expansion coverage mismatch')
    fasta=out/'expanded_members.faa'
    fasta.write_text(''.join('>'+identifier+'\n'+sequence+'\n' for identifier,sequence in sorted(expanded.items())))
    database=out/'expanded_members'
    run([c['makeblastdb'],'-in',fasta,'-dbtype','prot','-blastdb_version','4','-out',database],out/'makeblastdb.log')
    columns=dm['columns']+['score'];raw=out/'filtered_hits.tsv'
    command=[c['diamond'],'blastp','--query',c['query'],'--db',str(database),
             '--threads',str(c['threads']),'--'+settings['sensitivity'],'--evalue',str(cutoff),
             '--max-target-seqs',str(settings['max_target_seqs']),'--max-hsps',str(settings['max_hsps']),
             '--block-size',str(settings['block_size']),'--index-chunks',str(settings['index_chunks']),
             '--algo',str(c['seed_algorithm']),'--dbsize',str(dm['full_database_letters']),
             '--out',str(raw),'--outfmt','6']+columns
    run(command,out/'diamond.log')
    import csv
    with open(raw) as f:filtered=list(csv.DictReader(f,fieldnames=columns,delimiter='\t'))
    for r in filtered:
        if r['sseqid'] not in expanded or int(r['slen'])!=len(expanded[r['sseqid']]) or float(r['evalue'])>cutoff:
            raise ValueError('Unexpected filtered hit')
    write_tsv(out/'filtered_hits.with_headers.tsv',columns,filtered)
    print(json.dumps(dict(stage='member_search_complete',expanded_accessions=len(expanded),
                          filtered_accessions=len({r['sseqid'] for r in filtered}),alignment_rows=len(filtered))),flush=True)

    # Reuse the earlier verified duplicate-candidate cache, then retrieve all other
    # full-search proteins. One combined cache is used across every volume.
    dup=json.loads(Path(c['duplicate_summary']).read_text());seed=Path(dup['config']['output'])/'candidate_sequences.jsonl'
    if dup['status']!='complete' or dup['input_sha256']['direct_hits']!=inputs['direct_hits'] or dup['input_sha256']['manifest']!=inputs['direct_manifest']:
        raise ValueError('Duplicate seed receipt does not match this full search')
    if sha(seed)!=dup['output_sha256'][seed.name]:raise ValueError('Seed sequence cache changed')
    cache=out/'full_search_sequences.jsonl';cache_receipt=out/'sequence_cache_inputs.json'
    cache_identity=dict(direct_hits_sha256=inputs['direct_hits'],direct_manifest_sha256=inputs['direct_manifest'],seed_sha256=sha(seed))
    if cache.exists():
        if not cache_receipt.exists() or json.loads(cache_receipt.read_text())!=cache_identity:
            raise ValueError('Partial sequence cache provenance mismatch')
        records=[json.loads(line) for line in open(cache)]
    else:
        records=[json.loads(line) for line in open(seed)]
        save(cache_receipt,cache_identity)
        with open(cache,'w') as f:
            for r in records:f.write(json.dumps(r)+'\n')
    seen=set()
    for r in records:
        accession=r['accession']
        if accession in seen or accession not in lengths or r['status']!='verified':raise ValueError('Invalid cached accession')
        if len(r['sequence'])!=lengths[accession] or hashlib.sha256(r['sequence'].encode()).hexdigest()!=r['sha256']:
            raise ValueError('Invalid cached sequence')
        seen.add(accession)
    tasks=[];located=set();source_files=[];by_accession={r['accession']:r for r in records}
    for index,volume in enumerate(dm['volumes']):
        path=Path(c['direct_run'])/('shard_%02d'%index)/'hits.tsv'
        with open(path) as f:local={r[1] for r in csv.reader(f,delimiter='\t')}&set(lengths)
        if located&local:raise ValueError('Ambiguous full-search source volume')
        located.update(local)
        for accession in local&seen:
            if by_accession[accession]['volume']!=index:raise ValueError('Cached volume mismatch')
        if local:
            for ext in ('.pin','.phr','.psq'):
                file=Path(volume['prefix']+ext);st=file.stat()
                source_files.append(dict(path=str(file),bytes=st.st_size,mtime_ns=st.st_mtime_ns))
        if local-seen:tasks.append((index,volume['prefix'],{x:lengths[x] for x in local-seen}))
    if located!=set(lengths):raise ValueError('Full-search shard provenance incomplete')
    with open(cache,'a') as f,ProcessPoolExecutor(max_workers=c['workers']) as pool:
        futures=[pool.submit(extract,task) for task in tasks]
        for i,future in enumerate(as_completed(futures),1):
            batch=future.result()
            for r in batch:
                if r['status']!='verified':raise ValueError('Full sequence lookup unresolved: '+r['accession'])
                records.append(r);f.write(json.dumps(r)+'\n')
            f.flush()
            if i%c['progress_every_volumes']==0:
                print(json.dumps(dict(stage='full_sequences',volumes=i,total_volumes=len(tasks),records=len(records))),flush=True)
    full_by_accession={r['accession']:r['sequence'] for r in records}
    if set(full_by_accession)!=set(lengths):raise ValueError('Full sequence set incomplete')
    for accession in set(full_by_accession)&set(expanded):
        if full_by_accession[accession]!=expanded[accession]:raise ValueError('Same accession has differing full/expanded sequences: '+accession)
    for source in source_files:
        st=Path(source['path']).stat()
        if (st.st_size,st.st_mtime_ns)!=(source['bytes'],source['mtime_ns']):raise ValueError('BLAST source changed during retrieval')
    full_aliases=collections.defaultdict(set);filtered_aliases=collections.defaultdict(set)
    for identifier,sequence in full_by_accession.items():full_aliases[sequence].add(identifier)
    filtered_ids={r['sseqid'] for r in filtered}
    for identifier in filtered_ids:filtered_aliases[expanded[identifier]].add(identifier)
    full_set=set(full_aliases);filtered_set=set(filtered_aliases);candidate_set=set(expanded.values())
    metrics=compare_sequences(full_set,filtered_set,candidate_set)
    audit=[];common_sequences=full_set&filtered_set
    for sequence in full_set|filtered_set:
        status='common' if sequence in common_sequences else ('full_only' if sequence in full_set else 'filtered_only')
        audit.append(dict(sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),sequence_length=len(sequence),
                          comparison_status=status,in_expanded_candidates=int(sequence in candidate_set),
                          full_search_accessions=','.join(sorted(full_aliases[sequence])),
                          filtered_accessions=','.join(sorted(filtered_aliases[sequence]))))
    audit.sort(key=lambda r:(r['comparison_status'],r['sequence_sha256']))
    audit_columns=['sequence_sha256','sequence_length','comparison_status','in_expanded_candidates','full_search_accessions','filtered_accessions']
    write_tsv(out/'sequence_comparison.tsv',audit_columns,audit)
    write_tsv(out/'full_only_sequences.tsv',audit_columns,(r for r in audit if r['comparison_status']=='full_only'))
    write_tsv(out/'filtered_only_sequences.tsv',audit_columns,(r for r in audit if r['comparison_status']=='filtered_only'))
    write_tsv(out/'full_only_hits.tsv',list(direct[0]),(r for r in direct if full_by_accession[r['sseqid']] not in filtered_set))
    write_tsv(out/'filtered_only_hits.tsv',columns,(r for r in filtered if expanded[r['sseqid']] not in full_set))
    # A representative cutoff removes whole clusters. Quantify its tradeoff in
    # true sequence space while the full-search reference remains fixed.
    representative_e={}
    for r in reps:representative_e[r['sseqid']]=min(representative_e.get(r['sseqid'],float('inf')),float(r['evalue']))
    cluster_sequences=collections.defaultdict(set)
    for accession,clusters in member_clusters.items():
        for cluster in clusters:cluster_sequences[cluster].add(expanded[accession])
    curve=[]
    for threshold in c['representative_cutoffs']:
        sequences=set().union(*(values for cluster,values in cluster_sequences.items() if representative_e[cluster]<=threshold))
        common=sequences&full_set
        curve.append(dict(representative_evalue_cutoff=threshold,expanded_unique_sequences=len(sequences),
                          full_sequences_recovered=len(common),extra_sequences=len(sequences-full_set),
                          full_sequences_missed=len(full_set-sequences),recovery_percent=100*len(common)/len(full_set)))
    write_tsv(out/'representative_cutoff_tradeoff.tsv',list(curve[0]),curve)
    mixed=[cl for cl,seq in cluster_sequences.items() if seq&full_set and seq-full_set]
    result=dict(status='complete',query=next(iter({r['qseqid'] for r in direct})),
                original_cutoff=cutoff,full_database_letters=dm['full_database_letters'],
                expanded_accessions=len(expanded),expanded_unique_sequences=len(candidate_set),
                original_full_accessions=len(lengths),filtered_accessions=len(filtered_ids),filtered_alignment_rows=len(filtered),
                full_accession_duplicates=len(lengths)-len(full_set),
                shared_accessions=len(set(lengths)&filtered_ids),full_only_accessions=len(set(lengths)-filtered_ids),
                filtered_only_accessions=len(filtered_ids-set(lengths)),
                candidate_extra_sequences=len(candidate_set-full_set),
                mixed_clusters=len(mixed),representative_cutoff_tradeoff=curve,
                sequence_metrics=metrics,
                comparison_unit='Literal complete amino-acid strings; no trimming, residue replacement or reduced alphabet. SHA256 labels are accompanied by direct string-set comparison.',
                interpretation='Full search is an operational reference, not biological truth. Member filtering cannot recover sequences outside the expanded candidates. Subset search heuristics can differ from the full search.',
                command=command,columns=columns,config=c,config_sha256=sha(a.config),input_sha256=inputs,
                script_sha256=sha(__file__),helper_sha256=sha(helper),diamond_version=version,
                source_file_fingerprints=source_files,elapsed_seconds=time.time()-start)
    result['output_sha256']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name not in ('complete.json','config.json','run.log')}
    save(out/'complete.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('config','input_sha256','output_sha256','source_file_fingerprints','command','columns')},indent=2),flush=True)


if __name__=='__main__':main()
