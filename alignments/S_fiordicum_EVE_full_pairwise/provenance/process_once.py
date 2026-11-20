"""One-time full-hit pairwise A3M and tree; inputs supplied by config.json."""
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from Bio import SeqIO, Phylo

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
    expected={r.id for r in SeqIO.parse(c['reference_a3m'],'fasta') if r.id!=query.id}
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
    write_table(out/'expected_repr_missing_from_full.tsv',['protein_id'],[{'protein_id':a} for a in sorted(expected-set(seqs))])
    treeinput=''.join('>'+a+'\n'+''.join(x for x in s if not x.islower())+'\n' for a,s in a3m)
    cmd=[c['fasttree'],'-nopr','-seed',str(c['seed'])];commands.append(cmd)
    r=subprocess.run(cmd,input=treeinput,text=True,capture_output=True,check=True)
    (out/'query_anchored.tree.nwk').write_text(r.stdout);(out/'tree.log').write_text(r.stderr)
    tree=Phylo.read(out/'query_anchored.tree.nwk','newick')
    assert collections.Counter(t.name for t in tree.get_terminals())==collections.Counter(a for a,s in a3m)
    tree.ladderize();tips=tree.get_terminals();depth=tree.depths();ys={t:i for i,t in enumerate(tips)}
    for t in tree.get_nonterminals(order='postorder'):ys[t]=(ys[t.clades[0]]+ys[t.clades[-1]])/2
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    n=len(tips);height=max(10,n*.17+2);fig=plt.figure(figsize=(24,height));ax=fig.add_axes([.045,1/height,.31,1-3/height]);maxx=max(depth.values());labelx=maxx*1.025
    color=lambda a:'#2166ac' if a==query.id else ('#c8272c' if a not in expected else '#314754')
    for t in tree.find_clades():
        if t.clades:
            ax.plot([depth[t]]*2,[ys[t.clades[0]],ys[t.clades[-1]]],color='#606b76',lw=.65)
            for child in t.clades:ax.plot([depth[t],depth[child]],[ys[child]]*2,color=color(child.name) if child.is_terminal() else '#606b76',lw=.75)
    for t in tips:
        outside=t.name not in expected and t.name!=query.id
        ax.plot([depth[t],labelx],[ys[t]]*2,color='#ced3d8',lw=.35,ls=':')
        ax.text(labelx,ys[t],('★ ' if outside else '')+t.name,va='center',ha='left',fontfamily='DejaVu Sans Mono',fontsize=8.1,color=color(t.name),clip_on=False)
    ax.set_xlim(-maxx*.015,labelx);ax.set_ylim(n,-1);ax.set_yticks([]);ax.set_xlabel('Estimated substitutions per site')
    for side in ['top','right','left']:ax.spines[side].set_visible(False)
    fig.text(.045,1-.25/height,'S. fiordicum EVE — full-scan protein tree',fontsize=18,weight='bold',va='top')
    fig.text(.045,1-.65/height,f'{len(seqs):,} full-scan proteins + query • {len(set(seqs)-expected):,} outside the 331-protein repr set (red ★) • query blue',fontsize=12,va='top')
    fig.text(.045,1-1/height,'186 query-position columns; independent local alignments; unrooted FastTree JTT+CAT20. Drawing origin is arbitrary.',fontsize=11,va='top')
    fig.savefig(out/'query_anchored.tree.png',dpi=150,facecolor='white');plt.close(fig)
    (out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
    missing=len(expected-set(seqs))
    (out/'README.md').write_text(f'''# Full-scan pairwise alignment and tree

[Tree PNG](query_anchored.tree.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [Membership and scores](protein_membership_and_scores.tsv)

All **{len(seqs)} full-scan proteins** are included, plus the unchanged query.
**{len(set(seqs)-expected)} proteins outside the 331 passing representative-expanded proteins** are marked red with a star in the tree and `outside_repr_set=1` in A3M headers and the table. Original identifiers are unchanged. The query is blue.

The expected representative set has **{missing} proteins missing from the completed full scan**; these are listed separately in [the discrepancy table](expected_repr_missing_from_full.tsv). They were not added to the full scan.

Each protein was independently aligned to the query using exhaustive DIAMOND scoring. The best HSP was projected onto query coordinates; no multiple-sequence alignment algorithm was used. Lowercase insertions are unaligned between proteins and omitted from tree inference. Unaligned subject flanks are omitted, query positions outside each HSP padded with gaps. The table preserves original full-search fields and separate `pairwise_` fields. No further protein filtering was applied after traceback scoring.

FastTree uses JTT+CAT20, seed {c['seed']}, SH-like local support; the tree is unrooted. Its short, partially covered query-centered alignment supports exploratory interpretation only. All IDs and retained sequence substrings were validated. See complete.json and commands.json for provenance.
''')
    result={'status':'complete','full_proteins':len(seqs),'rows_including_query':len(a3m),'repr_set_proteins':len(expected),'common':len(set(seqs)&expected),'outside_repr_set':len(set(seqs)-expected),'expected_repr_missing_from_full':missing,'discrepancy_requires_investigation':bool(missing),'columns':len(qseq),'all_tip_ids_preserved':True,'all_retained_substrings_verified':True,'input_sha256':{str(p):digest(p) for p in [config,full/'manifest.json',full/'summary.json',comp/'complete.json',proteins,Path(c['reference_a3m'])]}}
    artifacts=['query_anchored.a3m','query_anchored.tree.nwk','query_anchored.tree.png','protein_membership_and_scores.tsv','expected_repr_missing_from_full.tsv','README.md','commands.json','tree.log']
    result['output_sha256']={n:digest(out/n) for n in artifacts}
    (out/'complete.json').write_text(json.dumps(result,indent=2)+'\n')
    (out/'full_hits.dmnd').unlink()
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main(Path(sys.argv[1]))
