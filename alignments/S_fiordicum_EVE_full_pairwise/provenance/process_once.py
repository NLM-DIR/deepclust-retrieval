"""One-time full-hit pairwise A3M; inputs supplied by config.json."""
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from Bio import SeqIO

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def write_table(path, fields, rows):
    with path.open('w') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)

def main(config):
    c=json.loads(config.read_text());out=Path(c['output']);full=Path(c['full_run']);comp=Path(c['comparison'])
    assert not (out/'complete.json').exists(), 'Already complete'
    manifest=json.loads((full/'manifest.json').read_text()); summary=json.loads((full/'summary.json').read_text())
    receipt=json.loads((comp/'complete.json').read_text())
    assert summary['status']=='complete' and receipt['status']=='complete'
    assert receipt['exact_sequence_comparison']['status']=='complete'
    proteins=comp/'full_hit_proteins.faa'
    assert digest(proteins)==receipt['output_sha256'][proteins.name]
    assert digest(full/'diamond.tsv')==summary['sha256']
    assert digest(c['query'])==manifest['query_sha256']
    seqs={r.id:str(r.seq) for r in SeqIO.parse(proteins,'fasta')}
    query=SeqIO.read(c['query'],'fasta');qseq=str(query.seq)
    with Path(c['reference_membership']).open() as h:
        expected={r['protein_id'] for r in csv.DictReader(h,delimiter='\t') if r['R']=='1'}
    assert len(expected)==c['expected_representative_proteins']
    with (full/'diamond.with_headers.tsv').open() as h:
        best={}
        for row in csv.DictReader(h,delimiter='\t'):
            assert float(row['evalue'])<=manifest['search_settings']['evalue']
            key=lambda r:(-float(r['bitscore']),float(r['evalue']),-int(r['length']))
            if row['sseqid'] not in best or key(row)<key(best[row['sseqid']]):best[row['sseqid']]=row
    assert set(seqs)==set(best) and len(best)==summary['distinct_subjects']
    commands=[]
    def run(cmd,log):
        commands.append(cmd);(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
        with (out/log).open('w') as h:subprocess.run(cmd,stdout=h,stderr=subprocess.STDOUT,check=True)
    db=out/'full_hits'
    run([c['diamond'],'makedb','--in',str(proteins),'--db',str(db),'--threads',str(c['threads'])],'makedb.log')
    fields=manifest['columns']+['score','qseq_gapped','sseq_gapped']
    run([c['diamond'],'blastp','--query',c['query'],'--db',str(db),'--threads',str(c['threads']),
         '--ultra-sensitive','--swipe','--evalue',str(c['pairwise_reporting_evalue']),'--max-target-seqs','0','--max-hsps','0',
         '--no-ranking','--block-size',str(c['block_size']),'--index-chunks',str(c['index_chunks']),
         '--dbsize',str(manifest['full_database_letters']),'--tmpdir',str(out),
         '--out',str(out/'all_hsps.tsv'),'--outfmt','6',*fields],'diamond.log')
    aligned={}
    with (out/'all_hsps.tsv').open() as h:
        for row in csv.DictReader(h,fieldnames=fields,delimiter='\t'):
            assert row['sseqid'] in seqs and row['qseqid']==query.id
            key=lambda r:(-float(r['bitscore']),-float(r['score']),float(r['evalue']),-int(r['length']))
            if row['sseqid'] not in aligned or key(row)<key(aligned[row['sseqid']]):aligned[row['sseqid']]=row
    assert set(aligned)==set(seqs), 'Some full hits lack pairwise traceback; inspect all_hsps.tsv'
    order=sorted(best,key=lambda a:(-float(best[a]['bitscore']),float(best[a]['evalue']),a))
    a3m=[(query.id,qseq)]; rows=[]
    for a in order:
        r=aligned[a];qg=r['qseq_gapped'];sg=r['sseq_gapped']
        qs,qe,ss,se=map(int,[r['qstart'],r['qend'],r['sstart'],r['send']])
        assert qg.replace('-','')==qseq[qs-1:qe]
        assert sg.replace('-','')==seqs[a][ss-1:se]
        assert len(qg)==len(sg)
        projected='-'*(qs-1)+''.join(s.lower() if q=='-' else s for q,s in zip(qg,sg))+'-'*(len(qseq)-qe)
        assert len(''.join(x for x in projected if not x.islower()))==len(qseq)
        assert projected.replace('-','').upper()==seqs[a][ss-1:se].upper()
        a3m.append((a,projected))
        row=dict(best[a]);row.update({'in_repr_set':int(a in expected),'outside_repr_set':int(a not in expected)})
        row.update({'pairwise_'+k:r[k] for k in fields})
        rows.append(row)
    write_table(out/'protein_membership_and_scores.tsv',manifest['columns']+['in_repr_set','outside_repr_set']+['pairwise_'+k for k in fields],rows)
    with (out/'query_anchored.a3m').open('w') as h:
        for a,s in a3m:
            note='role=query' if a==query.id else 'outside_repr_set='+str(int(a not in expected))
            h.write('>'+a+' '+note+'\n'+s+'\n')
    if expected-set(seqs):
        write_table(out/'expected_repr_missing_from_full.tsv',['protein_id'],[{'protein_id':a} for a in sorted(expected-set(seqs))])
    assert len(a3m)==len(seqs)+1 and {a for a,s in a3m}==set(seqs)|{query.id}
    missing=len(expected-set(seqs))
    result={'status':'complete','full_proteins':len(seqs),'rows_including_query':len(a3m),'repr_set_proteins':len(expected),'common':len(set(seqs)&expected),'outside_repr_set':len(set(seqs)-expected),'expected_repr_missing_from_full':missing,'discrepancy_requires_investigation':bool(missing),'columns':len(qseq),'all_alignment_ids_preserved':True,'all_retained_substrings_verified':True,'input_sha256':{str(p):digest(p) for p in [config,full/'manifest.json',full/'summary.json',comp/'complete.json',proteins,Path(c['reference_membership'])]}}
    artifacts=['query_anchored.a3m','protein_membership_and_scores.tsv','commands.json']
    if missing:artifacts.append('expected_repr_missing_from_full.tsv')
    result['output_sha256']={n:digest(out/n) for n in artifacts}
    (out/'complete.json').write_text(json.dumps(result,indent=2)+'\n')
    (out/'full_hits.dmnd').unlink()
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main(Path(sys.argv[1]))
