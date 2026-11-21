"""One-time export of the two approved full-hit protein/contig tables and FASTAs."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
from Bio import SeqIO


def canon(identifier):
    # Local source wrappers only; preserve accession versions and output IDs.
    return identifier[3:] if identifier.startswith('NR_') else identifier[8:] if identifier.startswith('GenBank_') else identifier


def read(path):
    with Path(path).open() as h:return list(csv.DictReader(h,delimiter='\t'))


def write(path,rows,fields):
    with path.open('w') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True);args=parser.parse_args();c=json.loads(args.config.read_text())
    for day in c['days']:
        out=Path(day['output_directory']);members=read(day['membership']);ids={r['protein_id'] for r in members};display={canon(k):k for k in ids};assert len(display)==len(ids)==day['expected_proteins']
        scores={}
        for source in day['score_tables']:
            for row in read(source['path']):
                key=row[source['id_column']];scores[key]=min(float(row['evalue']),scores.get(key,float('inf')))
        assert ids<=scores.keys() and all(scores[k]<=c['maximum_evalue'] for k in ids)
        seqs={}
        for source in day['protein_fastas']:
            for r in SeqIO.parse(source,'fasta'):
                key=canon(r.id)
                if key not in display:continue
                target=display[key];s=str(r.seq)
                assert target not in seqs or seqs[target]==s,'Conflicting full sequences: '+target
                seqs[target]=s
        assert set(seqs)==ids
        fasta=out/'full_proteins.faa'
        if fasta.exists():
            records=list(SeqIO.parse(fasta,'fasta'));assert len(records)==len(seqs) and {r.id:str(r.seq) for r in records}==seqs
        else:
            with fasta.open('w') as h:
                for key in sorted(ids):h.write('>'+key+'\n'+seqs[key]+'\n')
        relationships={};notes=set();seen=set();mapped=set();unresolved={};statuses=collections.defaultdict(set)
        source_rows=read(day['mapping'])
        for r in source_rows:
            key=canon(r['protein_id']);assert key in display,key
            protein=display[key];seen.add(protein);contig=r['nucleotide_id'];length=r[day['length_field']]
            if contig:
                length=int(length);assert length>0
                pair=(protein,contig);assert pair not in relationships or relationships[pair]==length,'Conflicting contig lengths'
                relationships[pair]=length;mapped.add(protein);statuses[r['status']].add(protein)
            else:
                assert not length;unresolved[protein]=r['reason']
            notes.add((protein,contig,str(length),r.get('fasta_id',''),r.get('taxon',''),r['status'],r['sequence_kind'],r['reason']))
        assert seen==ids and mapped|unresolved.keys()==ids
        rows=[dict(protein_id=p,contig_id=n,contig_length=length) for (p,n),length in sorted(relationships.items())]
        rows.extend(dict(protein_id=p,contig_id='',contig_length='') for p in sorted(ids-mapped));rows.sort(key=lambda r:(-int(r['contig_length']) if r['contig_length'] else float('inf'),r['protein_id'],r['contig_id']))
        write(out/'protein_contigs.tsv',rows,['protein_id','contig_id','contig_length'])
        fields=['protein_id','contig_id','contig_length','nucleotide_fasta_id','taxon','mapping_status','sequence_kind','reason']
        write(out/'protein_contigs.notes.tsv',[dict(zip(fields,r)) for r in sorted(notes)],fields)
        inputs=[day['membership'],day['mapping']]+day['protein_fastas']+[x['path'] for x in day['score_tables']]
        receipt=dict(day=day['name'],scope='All original per-day hits, no motif filter; query sequence excluded',table_order='contig_length descending; unresolved last; ties by protein_id and contig_id',maximum_evalue_allowed=c['maximum_evalue'],largest_best_hit_evalue=max(scores[k] for k in ids),protein_count=len(ids),proteins_with_contigs=len(mapped),unresolved_proteins=len(ids-mapped),distinct_protein_contig_pairs=len(relationships),table_rows=len(rows),mapping_status_protein_counts={k:len(v) for k,v in statuses.items()},unresolved_reasons=dict(collections.Counter(unresolved.values())),input_sha256={str(p):sha(p) for p in inputs},output_sha256={p.name:sha(p) for p in [fasta,out/'protein_contigs.tsv',out/'protein_contigs.notes.tsv']},protein_fasta_path=str(fasta.resolve()),nucleotide_fasta_path=day.get('nucleotide_fasta'),validation=dict(all_protein_ids_match_fasta=True,every_protein_has_qualifying_hit=True,all_mapped_lengths_positive=True,no_conflicting_lengths=True,all_source_mapping_rows_accounted_for=True),ncbi_wrapper_note='NR_ and GenBank_ are local source labels; accession/version identity is matched exactly and published per-day protein IDs are preserved.')
        (out/'protein_contigs.complete.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(json.dumps({k:v for k,v in receipt.items() if k not in ('input_sha256','output_sha256')},indent=2),flush=True)

if __name__=='__main__':main()
