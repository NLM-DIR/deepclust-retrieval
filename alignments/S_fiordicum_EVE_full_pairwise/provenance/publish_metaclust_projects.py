"""Merge the verified Metaclust follow-up into the two frozen full-hit exports."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO


def read(path):
    with Path(path).open() as f:
        r=csv.DictReader(f,delimiter='\t');return r.fieldnames,list(r)


def write(path,fields,rows):
    partial=path.with_suffix(path.suffix+'.partial')
    with partial.open('w') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    partial.replace(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',type=Path,required=True)
    p.add_argument('--followup',type=Path,required=True)
    a=p.parse_args();config=json.loads(a.config.read_text())
    report=json.loads((a.followup/'report.json').read_text())
    assert report['status'] in ('complete','finished_with_unresolved')
    _,followup=read(a.followup/'protein_to_nucleotide.tsv')
    updates=defaultdict(dict)
    for row in followup:updates[row['protein_id']][row['nucleotide_id']]=row
    new_sequences={r.id:str(r.seq) for r in SeqIO.parse(a.followup/'nucleotides.fna','fasta')}
    for day in config['days']:
        mapping=Path(day['mapping']);directory=mapping.parent
        fields,oldrows=read(mapping);rows=[];affected=set();old_mapped={r['protein_id'] for r in oldrows if r['nucleotide_id']}
        oldids={r['protein_id'] for r in oldrows};assert len(oldids)==day['expected_proteins']
        for row in oldrows:
            protein=row['protein_id']
            if protein not in updates:
                rows.append(row);continue
            if protein in affected:continue
            affected.add(protein)
            for update in updates[protein].values():
                r=dict(row);r.update(nucleotide_id=update['nucleotide_id'],reason=update['reason'])
                r['status']='retrieved' if r['nucleotide_id'] else 'mapping_unresolved' if 'input_row' in fields else 'unresolved'
                r[day['length_field']]=update['length'];r['fasta_id']=update['fasta_id'];r['sequence_kind']=update['sequence_kind']
                r['sequence_sha256']=update['sha256']
                evidence=json.loads(update['evidence']) if update['evidence'] else dict(reason=update['reason'],followup=str(a.followup/'report.json'))
                if r['nucleotide_id']:
                    seq=new_sequences[r['fasta_id']];assert len(seq)==int(r[day['length_field']]);assert hashlib.sha256(seq.encode()).hexdigest()==r['sequence_sha256']
                    r['taxon']=evidence.get('taxon','')
                    if 'retrieval_method' in fields:r['retrieval_method']='IMG_direct_full_scaffold_export'
                column='mapping_evidence' if 'mapping_evidence' in fields else 'evidence_json'
                r[column]=json.dumps(evidence,sort_keys=True)
                if 'retrieval_evidence' in fields:r['retrieval_evidence']=str(a.followup/'report.json')
                rows.append(r)
        fasta=Path(day['nucleotide_fasta']);observed={};bases=0
        for record in SeqIO.parse(fasta,'fasta'):
            assert record.id not in observed
            observed[record.id]=len(record.seq);bases+=len(record.seq)
        needed={r['fasta_id']:int(r[day['length_field']]) for r in rows if r['nucleotide_id']}
        with fasta.open('a') as out:
            for identifier,length in needed.items():
                if identifier in observed:
                    assert observed[identifier]==length;continue
                seq=new_sequences[identifier];assert len(seq)==length
                out.write('>'+identifier+'\n')
                for i in range(0,len(seq),80):out.write(seq[i:i+80]+'\n')
                observed[identifier]=length;bases+=length
        assert set(observed)==set(needed),'Orphan or missing FASTA records'
        unresolved=[r for r in rows if not r['nucleotide_id']]
        write(mapping,fields,rows);write(directory/'unresolved.tsv',fields,unresolved)
        if (directory/'mapping_unresolved.tsv').exists():write(directory/'mapping_unresolved.tsv',fields,unresolved)
        mapped={r['protein_id'] for r in rows if r['nucleotide_id']};assert mapped|{r['protein_id'] for r in unresolved}==oldids
        receipt_path=directory/'completion.json';receipt=json.loads(receipt_path.read_text())
        delta=len(mapped-old_mapped)
        receipt.update(distinct_full_records=len(observed),bases=bases)
        for key in ['proteins_with_any_nucleotides','proteins_with_nucleotides','mapped_proteins']:
            if key in receipt:receipt[key]=len(mapped)
        for key in ['unresolved_proteins','mapping_unresolved_proteins']:
            if key in receipt:receipt[key]=len(oldids-mapped)
        if 'officially_retrieved_proteins' in receipt:receipt['officially_retrieved_proteins']+=delta
        if 'official_full_records' in receipt:receipt['official_full_records']=len({r['fasta_id'] for r in rows if r['nucleotide_id'] and r['status']!='alignment_candidate'})
        if 'retrieved_relationships' in receipt:receipt['retrieved_relationships']=sum(bool(r['nucleotide_id']) for r in rows)
        if 'providers' in receipt:
            for provider,value in receipt['providers'].items():
                group={r['protein_id'] for r in rows if r['provider']==provider};recovered=group&mapped
                value.update(retrieved_proteins=len(recovered),unresolved_proteins=len(group-recovered))
        receipt['metaclust_project_followup']=dict(report=str(a.followup/'report.json'),
            recovered_proteins=sorted(affected&mapped),unresolved_proteins=sorted(affected-mapped),
            method='project_AA_SHA256_then_official_original_scaffold_ID_and_direct_full_export',
            full_project_protein_FASTA_retained=False,translation_performed=False)
        for name in ['protein_to_nucleotide.tsv','unresolved.tsv','mapping_unresolved.tsv','full_nucleotides.fna']:
            path=directory/name
            if not path.exists():continue
            sha=hashlib.sha256(path.read_bytes()).hexdigest()
            if 'outputs' in receipt and name in receipt['outputs']:receipt['outputs'][name]=dict(bytes=path.stat().st_size,sha256=sha)
            if 'output_sha256' in receipt:receipt['output_sha256'][name]=sha
        receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
        print(json.dumps(dict(day=day['name'],proteins=len(oldids),recovered=len(mapped),unresolved=len(oldids-mapped),
            added_proteins=delta,distinct_nucleotides=len(observed),nucleotide_fasta=str(fasta))),flush=True)

if __name__=='__main__':main()
