#!/usr/bin/env python3
"""Rescore exact selected protein sequences independently, preserving full search-space size."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import statistics
import time

from scripts.deepclust.search.compare_hit_sequence_duplicates import rows, sha, write_tsv
from scripts.deepclust.search.evaluate_representative_search import command, best_rows, distribution, save


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    c = json.loads(Path(args.config).read_text())
    out = Path(c['output']);out.mkdir(exist_ok=True)
    if (out/'complete.json').exists():raise ValueError('Completed subset run exists')
    start = time.monotonic()
    manifest = json.loads(Path(c['manifest']).read_text())
    if sha(c['query']) != manifest['query_sha256']:raise ValueError('Query differs')
    cache_receipt = json.loads(Path(c['cache_receipt']).read_text())
    if sha(c['sequence_cache']) != cache_receipt['output_sha256'][Path(c['sequence_cache']).name]:raise ValueError('Sequence cache differs')
    selection = {r['sequence_sha256']:r for r in rows(c['selection'])}
    original = {r['sseqid']:r for r in rows(c['original_hits'])}
    candidates = defaultdict(list)
    with open(c['sequence_cache']) as stream:
        for line in stream:
            r = json.loads(line)
            if r['sha256'] in selection:
                if hashlib.sha256(r['sequence'].encode()).hexdigest() != r['sha256']:raise ValueError('Sequence digest mismatch')
                if len(r['sequence']) != int(selection[r['sha256']]['sequence_length']):raise ValueError('Sequence length mismatch')
                candidates[r['sha256']].append(r)
    if candidates.keys() != selection.keys():raise ValueError('Missing selected sequences')
    if c['accession_policy'] != 'lexicographically_first':raise ValueError('Unsupported accession policy')
    chosen = {min(v,key=lambda r:r['accession'])['accession']:min(v,key=lambda r:r['accession']) for v in candidates.values()}
    if not chosen.keys() <= original.keys():raise ValueError('Selected accession absent from original full scan')
    fasta = out/'selected.faa'
    fasta.write_text(''.join('>'+a+'\n'+r['sequence']+'\n' for a,r in sorted(chosen.items())))
    save(out/'selection_provenance.json',[dict(accession=a,sequence_sha256=r['sha256'],source_volume_index=r['volume'],oid=r['oid']) for a,r in sorted(chosen.items())])
    db = out/'selected'
    command([c['makeblastdb'],'-in',fasta,'-dbtype','prot','-blastdb_version','4','-out',db],out/'makeblastdb.log')
    s = manifest['search_settings'];columns = manifest['columns']+['score']
    argv=[c['diamond'],'blastp','--query',c['query'],'--db',str(db),'--threads',str(c['threads']),
          '--'+s['sensitivity'],'--evalue',str(s['evalue']),'--max-target-seqs',str(s['max_target_seqs']),
          '--max-hsps',str(s['max_hsps']),'--block-size',str(s['block_size']),'--index-chunks',str(s['index_chunks']),
          '--algo',str(c['seed_algorithm']),'--dbsize',str(manifest['full_database_letters'])]
    if not isinstance(c['no_ranking'],bool):raise ValueError('Explicit no_ranking boolean required')
    if c['no_ranking']:argv.append('--no-ranking')
    argv+=['--out',str(out/'hits.tsv'),'--outfmt','6']+columns
    align_start=time.monotonic();command(argv,out/'diamond.log');align_seconds=time.monotonic()-align_start
    best=best_rows(out/'hits.tsv',columns)
    table=[]
    for accession,r in sorted(chosen.items()):
        old=original[accession];hit=best.get(accession,{})
        item=dict(accession=accession,sequence_sha256=r['sha256'],sequence_length=len(r['sequence']),
                  original_bitscore=old['bitscore'],original_evalue=old['evalue'],rerun_reported=int(bool(hit)),
                  rerun_bitscore=hit.get('bitscore',''),rerun_evalue=hit.get('evalue',''),rerun_raw_score=hit.get('score',''),
                  identical_original_fields=int(bool(hit) and all(hit[k]==old[k] for k in manifest['columns'])))
        table.append(item)
    write_tsv(out/'score_comparison.tsv',list(table[0]),table)
    write_tsv(out/'hits.with_headers.tsv',columns,list(best.values()))
    bins=[];previous=None
    for bound in c['evalue_bin_upper_bounds']:
        bins.append(dict(lower_exclusive=previous,upper_inclusive=bound,count=sum((previous is None or float(h['evalue'])>previous) and float(h['evalue'])<=bound for h in best.values())))
        previous=bound
    result=dict(status='complete',selected_unique_sequences=len(chosen),reported_sequences=len(best),
        identical_to_original_all_fields=sum(x['identical_original_fields'] for x in table),
        original_distribution=distribution([original[a] for a in chosen]),rerun_distribution=distribution(list(best.values())),
        raw_score_distribution=dict(min=min(int(h['score']) for h in best.values()),median=statistics.median(int(h['score']) for h in best.values()),max=max(int(h['score']) for h in best.values())),
        evalue_bins=bins,strongest_hits=sorted(best.values(),key=lambda h:float(h['evalue']))[:c['examples']],
        weakest_hits=sorted(best.values(),key=lambda h:float(h['evalue']),reverse=True)[:c['examples']],
        missing=sorted(chosen.keys()-best.keys()),command=argv,full_database_letters=manifest['full_database_letters'],
        alignment_seconds=align_seconds,elapsed_seconds=time.monotonic()-start,
        input_sha256={k:sha(c[k]) for k in ('manifest','original_hits','query','selection','sequence_cache','cache_receipt')},
        config_sha256=sha(args.config),script_sha256=sha(__file__),diamond_sha256=sha(c['diamond']))
    result['output_sha256']={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='config.json'}
    save(out/'complete.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('input_sha256','output_sha256','command','strongest_hits','weakest_hits')},indent=2))


if __name__=='__main__':main()
