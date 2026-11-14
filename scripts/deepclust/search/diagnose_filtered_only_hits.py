#!/usr/bin/env python3
"""Rerun filtered-only proteins from the original BLAST database without an effective E-value cutoff."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import collections
import hashlib
import json
from pathlib import Path
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume, rows, sha, write_tsv
from scripts.deepclust.search.evaluate_representative_search import command, best_rows, rows_with_columns, save


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--config',required=True)
    args=ap.parse_args();c=json.loads(Path(args.config).read_text());start=time.time()
    out=Path(c['output']);out.mkdir(exist_ok=True)
    if (out/'complete.json').exists():raise ValueError('Diagnostic already completed')
    manifest=json.loads(Path(c['direct_manifest']).read_text())
    if sha(c['query'])!=manifest['query_sha256']:raise ValueError('Query fingerprint differs')
    filtered={r['sseqid']:r for r in rows(c['filtered_only_hits'])}
    original={r['sseqid']:r for r in rows(c['direct_hits'])}
    if set(filtered)&set(original):raise ValueError('Input is not accession-disjoint from full search')
    expected={r['member_id']:r['member_sequence'] for r in rows(c['expansion']) if r['member_id'] in filtered}
    presence=json.loads(Path(c['source_presence']).read_text());sources=collections.defaultdict(list)
    for r in presence['records']:
        if r['accession'] in filtered:sources[r['source_volume']].append(r)
    found={};provenance=[]
    for prefix,rs in sources.items():
        volume=Volume(prefix)
        try:
            for r in rs:
                accession=r['accession'];oid=r['oid']
                if volume.title(oid)!=accession:raise ValueError('Source title changed')
                sequence=volume.sequence(oid)
                if sequence!=expected[accession] or len(sequence)!=int(filtered[accession]['slen']):raise ValueError('Source sequence differs')
                if accession in found:raise ValueError('Duplicate source accession')
                found[accession]=sequence
                provenance.append(dict(accession=accession,source_volume=prefix,oid=oid,length=len(sequence),
                                       sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest()))
        finally:volume.close()
    if set(found)!=set(filtered):raise ValueError('Missing source sequences')
    fasta=out/'source_proteins.faa';fasta.write_text(''.join('>'+a+'\n'+s+'\n' for a,s in sorted(found.items())))
    save(out/'source_provenance.json',provenance)
    database=out/'source_proteins'
    command([c['makeblastdb'],'-in',fasta,'-dbtype','prot','-blastdb_version','4','-out',database],out/'makeblastdb.log')
    settings=manifest['search_settings'];columns=manifest['columns']+['score','qseq_gapped','sseq_gapped']
    commands={};best={}
    for mode in ('seeded','exhaustive'):
        target=out/(mode+'.tsv')
        argv=[c['diamond'],'blastp','--query',c['query'],'--db',str(database),'--threads',str(c['threads']),
              '--'+settings['sensitivity'],'--evalue',str(c['diagnostic_evalue']),
              '--max-target-seqs',str(settings['max_target_seqs']),'--max-hsps',str(settings['max_hsps']),
              '--block-size',str(settings['block_size']),'--index-chunks',str(settings['index_chunks']),
              '--dbsize',str(manifest['full_database_letters']),'--out',str(target),'--outfmt','6']+columns
        argv+=['--swipe'] if mode=='exhaustive' else ['--algo',str(c['seed_algorithm'])]
        command(argv,out/(mode+'.log'));commands[mode]=argv
        best[mode]=best_rows(target,columns)
        write_tsv(out/(mode+'.with_headers.tsv'),columns,rows_with_columns(target,columns))
    if set(best['exhaustive'])!=set(filtered):raise ValueError('Exhaustive run did not return every requested protein')
    report=[]
    for accession,r in sorted(filtered.items()):
        item=dict(accession=accession,length=r['slen'],original_full_search='not_reported',
                  filtered_bitscore=r['bitscore'],filtered_evalue=r['evalue'],filtered_qcovhsp=r['qcovhsp'])
        for mode in best:
            hit=best[mode].get(accession,{})
            for field in ('bitscore','score','evalue','pident','qstart','qend','sstart','send','qcovhsp','scovhsp'):
                item[mode+'_'+field]=hit.get(field,'')
        report.append(item)
    write_tsv(out/'score_comparison.tsv',list(report[0]),report)
    exact={mode:sum(all(hit[k]==filtered[a][k] for k in manifest['columns']) for a,hit in data.items()) for mode,data in best.items()}
    significant={mode:sum(float(r['evalue'])<=settings['evalue'] for r in data.values()) for mode,data in best.items()}
    result=dict(status='complete',proteins=len(filtered),seeded_reported=len(best['seeded']),exhaustive_reported=len(best['exhaustive']),
                identical_to_member_filter_all_original_columns=exact,passing_original_cutoff=significant,
                original_full_search_evalues='Not available: the original run did not report these subjects. Missing output is not a numeric E-value.',
                diagnostic_evalue=c['diagnostic_evalue'],database_letters=manifest['full_database_letters'],
                original_cutoff=settings['evalue'],commands=commands,columns=columns,config=c,
                input_sha256={k:sha(c[k]) for k in ('query','direct_manifest','direct_hits','filtered_only_hits','expansion','source_presence')},
                diamond_sha256=sha(c['diamond']),member_filter_diamond_sha256=sha(c['member_filter_diamond']),
                script_sha256=sha(__file__),config_sha256=sha(args.config),elapsed_seconds=time.time()-start)
    result['output_sha256']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name not in ('complete.json','config.json','run.log')}
    save(out/'complete.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('commands','columns','config','input_sha256','output_sha256')},indent=2),flush=True)


if __name__=='__main__':main()
