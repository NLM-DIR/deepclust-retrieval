"""Publish the four verified SMAGs recoveries into the first-day nucleotide export."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from scripts.deepclust.common.nucleotide_common import fasta_records, now

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--output',type=Path,required=True)
p.add_argument('--retrieval',type=Path,required=True)
a=p.parse_args();output=a.output
def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
records=read(a.retrieval/'protein_to_nucleotide.tsv')
assert len(records)==4 and all(r['provider']=='agnostos' and r['status']=='recovered' for r in records)
with (a.retrieval/'nucleotides.fna').open() as f:sequences={h.split()[0]:s for h,s in fasta_records(f)}
for r in records:
    s=sequences[r['fasta_id']]
    assert len(s)==int(r['length']) and hashlib.sha256(s.encode()).hexdigest()==r['sha256']
with (output/'protein_to_nucleotide.tsv').open() as f:
    reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames;old=list(reader)
proteins={r['protein_id'] for r in records}
assert proteins<={r['protein_id'] for r in old}
rows=[r for r in old if r['protein_id'] not in proteins]
for r in records:
    ev=json.loads(r['evidence'])
    rows.append(dict(protein_id=r['protein_id'],lookup_protein_id=r['protein_id'],provider='agnostos',
        nucleotide_id=ev['source_contig_id'],fasta_id=r['fasta_id'],taxon='',length=r['length'],
        sequence_kind=r['sequence_kind'],status='retrieved',reason='',sequence_sha256=r['sha256'],
        mapping_evidence=r['evidence'],retrieval_evidence=json.dumps(dict(receipt=str(a.retrieval/'report.json'),full_record=True))))
seen={};bases=0
with (output/'full_nucleotides.fna').open() as f:
    for h,s in fasta_records(f):
        key=h.split()[0];assert key not in seen
        seen[key]=hashlib.sha256(s.upper().encode()).hexdigest();bases+=len(s)
new=[]
for r in records:
    key=r['fasta_id']
    if key in seen:assert seen[key]==r['sha256']
    else:new.append(r);seen[key]=r['sha256'];bases+=int(r['length'])
if new:
    with (output/'full_nucleotides.fna.partial').open('w') as f:
        with (output/'full_nucleotides.fna').open() as original:shutil.copyfileobj(original,f)
        for r in new:
            f.write('>'+r['fasta_id']+' original_id='+json.loads(r['evidence'])['source_contig_id']+'\n')
            s=sequences[r['fasta_id']]
            for start in range(0,len(s),80):f.write(s[start:start+80]+'\n')
    (output/'full_nucleotides.fna.partial').replace(output/'full_nucleotides.fna')
rows.sort(key=lambda r:(-int(r['length']) if r['length'] else float('inf'),r['protein_id'],r['nucleotide_id']))
for name,subset in [('protein_to_nucleotide.tsv',rows),('unresolved.tsv',[r for r in rows if r['status']=='unresolved'])]:
    with (output/(name+'.partial')).open('w') as f:
        w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(subset)
    (output/(name+'.partial')).replace(output/name)
grouped=collections.defaultdict(list)
for r in rows:grouped[r['protein_id']].append(r)
missing=sorted(p for p,v in grouped.items() if all(r['status']=='unresolved' for r in v))
(output/'missing_proteins.txt').write_text('\n'.join(missing)+'\n')
with (output/'protein_status.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['protein_id','official_parents_retrieved','LOGAN_candidate_contigs','accepted_source_variants','status'])
    for p,v in sorted(grouped.items()):
        c=collections.Counter(r['status'] for r in v)
        status='official_parents_retrieved' if c['retrieved'] else 'accepted_source_variant' if c['accepted_source_variant'] else 'LOGAN_candidates_only' if c['alignment_candidate'] else 'unresolved'
        w.writerow([p,c['retrieved'],c['alignment_candidate'],c['accepted_source_variant'],status])
final=json.loads((output/'completion.json').read_text())
final['previous_completion']=final['completed'];final['completed']=now();final['smags_followup']=str(a.retrieval/'report.json')
final.update(officially_retrieved_proteins=sum(any(r['status']=='retrieved' for r in v) for v in grouped.values()),
    proteins_with_any_nucleotides=len(grouped)-len(missing),unresolved_proteins=len(missing),
    distinct_full_records=len(seen),bases=bases,official_full_records=len({r['fasta_id'] for r in rows if r['status']=='retrieved'}))
final['official']['scope']='Frozen original mapping export before the separately recorded UPI and SMAGs follow-ups'
for name in final['outputs']:
    path=output/name;h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''):h.update(block)
    final['outputs'][name]=dict(bytes=path.stat().st_size,sha256=h.hexdigest())
assert set(r['fasta_id'] for r in rows if r['status']!='unresolved')==set(seen)
(output/'completion.json').write_text(json.dumps(final,indent=2)+'\n')
print(json.dumps({k:v for k,v in final.items() if k not in ('official','logan','public_N_validation','outputs')},indent=2))
