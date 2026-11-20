"""Rebuild the approved first-day-only motif tree from uniform cached alignments."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from Bio import Phylo, SeqIO


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True);a=parser.parse_args();c=json.loads(a.config.read_text());src=Path(c['source_directory']);out=Path(c['output']);out.mkdir(exist_ok=True,parents=True);p=c['prefix'];sp=c['source_prefix'];q=c['query1']
    sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    inputs={name:sha(src/(sp+'.'+name)) for name in ['a3m','membership.tsv','full_proteins.faa','scores.tsv','plot_data.json']}
    data=json.loads((src/(sp+'.plot_data.json')).read_text())
    members=[r for r in data['members'] if r['role']=='protein' and r['present_day1']]
    keep={r['protein_id'] for r in members};assert len(keep)==c['expected_proteins'];assert all(not r['new_day2'] and r['membership_source']=='day1' for r in members)
    assert c['excluded_query'] not in keep
    selected=keep|{q};alignment={r.id:r for r in SeqIO.parse(src/(sp+'.a3m'),'fasta') if r.id in selected};assert set(alignment)==selected
    projected={k:''.join(x for x in str(r.seq) if not x.islower()) for k,r in alignment.items()}
    assert {len(x) for x in projected.values()}=={c['expected_columns']}
    assert all(re.fullmatch(c['motif_regex'],projected[k][c['motif_start']-1:c['motif_end']]) for k in keep)
    order=[q]+sorted(keep);stream=''.join('>'+k+'\n'+projected[k]+'\n' for k in order)
    cmd=[c['fasttree'],'-nopr','-seed',str(c['seed'])]
    result=subprocess.run(cmd,input=stream,text=True,capture_output=True,check=True)
    (out/(p+'.tree.nwk')).write_text(result.stdout);(out/(p+'.tree.log')).write_text(result.stderr)
    tree=Phylo.read(out/(p+'.tree.nwk'),'newick');tree.ladderize();order=[t.name for t in tree.get_terminals()];assert len(order)==len(selected) and set(order)==selected
    with (out/(p+'.a3m')).open('w') as h:
        for k in order:h.write('>'+alignment[k].description+'\n'+str(alignment[k].seq)+'\n')
    proteins={r.id:r for r in SeqIO.parse(src/(sp+'.full_proteins.faa'),'fasta') if r.id in selected};assert set(proteins)==selected
    with (out/(p+'.full_proteins.faa')).open('w') as h:
        for k in order:h.write('>'+k+'\n'+str(proteins[k].seq)+'\n')
    for suffix,idfield in [('membership.tsv','protein_id'),('scores.tsv','sseqid')]:
        with (src/(sp+'.'+suffix)).open() as h:
            reader=csv.DictReader(h,delimiter='\t');fields=reader.fieldnames;rows={r[idfield]:r for r in reader if r[idfield] in keep}
        assert set(rows)==keep
        with (out/(p+'.'+suffix)).open('w') as h:
            w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows[k] for k in order if k in keep)
    metadata=dict(query1=q,query2=None,query_length=c['expected_columns'],members=members,families={k:v for k,v in data['families'].items() if k in keep},scores={k:data['scores'][k] for k in keep})
    (out/'plot_data.json').write_text(json.dumps(metadata,indent=2)+'\n')
    assert all(sha(src/(sp+'.'+name))==digest for name,digest in inputs.items())
    receipt=dict(status='inferred',proteins=len(keep),rows=len(selected),query=q,excluded_query=c['excluded_query'],excluded_second_day_additions=sum(r['role']=='protein' and bool(r['new_day2']) for r in data['members']),motif_regex=c['motif_regex'],motif_positions=[c['motif_start'],c['motif_end']],all_proteins_motif_verified=True,columns=c['expected_columns'],query_row=order.index(q)+1,fasttree_command=cmd,input_stream_sha256=hashlib.sha256(stream.encode()).hexdigest(),input_sha256=inputs,uniform_alignments_reused_unchanged=True,first_day_source_flags_preserved=True,original_inputs_unchanged=True)
    (out/(p+'.complete.json')).write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)
    subprocess.run([sys.executable,c['tree_renderer'],str(a.config)],check=True)

if __name__=='__main__':main()
