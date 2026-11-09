#!/usr/bin/env python3
"""Compare every requested MGnify occurrence with persisted full-contig links."""
import hashlib
import json
from pathlib import Path
import sqlite3

from nucleotide_common import fasta_records,mgnify_location_key,now,write_json
from script_config import ArgumentParser


def audit(state,occurrences,verify_files=False):
    expected=set();stored=set();missing_proteins=[];status_counts={};links=0;versions={};checked_files={};missing_pipeline_provenance=0
    with sqlite3.connect(state.resolve().as_uri()+'?mode=ro',uri=True) as db,sqlite3.connect(occurrences.resolve().as_uri()+'?mode=ro',uri=True) as metadata:
        # Release the SQLite read cursor before slow FASTA verification so the
        # audit cannot block a concurrent retrieval writer for its full duration.
        tasks=db.execute('SELECT protein,status,records FROM tasks').fetchall()
        for protein,status,records in tasks:
            accession=protein.removeprefix('Mgnify_')
            if not accession.startswith('MGYP'):raise ValueError('Invalid MGnify protein: '+protein)
            number=int(accession[4:]);wanted=set();present=set()
            searched=metadata.execute('SELECT occurrences FROM searched WHERE protein_id=?',(number,)).fetchone()
            if searched is None:raise ValueError('Protein has not completed occurrence mapping: '+protein)
            rows=metadata.execute('SELECT payload FROM occurrences WHERE protein_id=?',(number,)).fetchall()
            if searched[0]!=len(rows):raise ValueError('Incomplete occurrence cache: '+protein)
            for (payload,) in rows:
                row=json.loads(payload)
                location=dict(row,start=row['start_position'],end=row['end_position'])
                key=(number,)+mgnify_location_key(location);wanted.add(key)
                versions[key]=round(float(row['pipeline_version']),1)
            for record in json.loads(records):
                location=record.get('location')
                if not location:raise ValueError('Stored MGnify link lacks occurrence provenance: '+protein)
                key=(number,)+mgnify_location_key(location);present.add(key);links+=1
                if 'pipeline_version' not in location:missing_pipeline_provenance+=1
                elif key in versions and round(float(location['pipeline_version']),1)!=versions[key]:
                    raise ValueError('Stored pipeline version differs: '+protein)
                if verify_files:
                    path=Path(record['path'])
                    if str(path) not in checked_files:
                        with path.open() as inp:seqs=list(fasta_records(inp))
                        if len(seqs)!=1:raise ValueError('Expected one full contig per cached file: '+str(path))
                        sequence=seqs[0][1].upper()
                        checked_files[str(path)]=(len(sequence),hashlib.sha256(sequence.encode()).hexdigest())
                    if checked_files[str(path)]!=(record['length'],record['sha256']):raise ValueError('Cached contig fingerprint differs: '+str(path))
            expected.update(wanted);stored.update(present)
            missing=wanted-present
            if missing:
                missing_proteins.append(protein);status_counts[status]=status_counts.get(status,0)+len(missing)
            if status=='downloaded' and missing:status_counts['incorrectly_marked_complete']=status_counts.get('incorrectly_marked_complete',0)+1
    return dict(updated=now(),state=str(state.resolve()),occurrences=str(occurrences.resolve()),expected_occurrence_keys=len(expected),stored_links=links,
                stored_occurrence_keys=len(stored),missing_occurrences=len(expected-stored),missing_occurrence_proteins=len(missing_proteins),
                missing_by_task_status=status_counts,extra_occurrence_keys_not_in_release=len(stored-expected),
                verified_contig_files=len(checked_files),links_without_saved_pipeline_version=missing_pipeline_provenance,missing_keys=sorted(expected-stored),missing_proteins=missing_proteins)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--state',type=Path,required=True)
    parser.add_argument('--occurrences',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--verify-files',action='store_true')
    args=parser.parse_args();result=audit(args.state,args.occurrences,args.verify_files)
    args.output.parent.mkdir(parents=True,exist_ok=True);write_json(args.output,result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('missing_keys','missing_proteins')}))


if __name__=='__main__':main()
