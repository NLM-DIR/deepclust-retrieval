#!/usr/bin/env python3
"""Compare every requested MGnify occurrence with persisted full-contig links."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sqlite3

from scripts.deepclust.common.nucleotide_common import fasta_records,mgnify_location_key,now,write_json,validate_nucleotide
from scripts.deepclust.common.script_config import ArgumentParser


def audit(state,occurrences,verify_files=False,aggregate_fasta=None):
    expected=set();stored=set();missing_proteins=[];status_counts={};links=0;versions={};expected_lengths={};checked_files={};missing_pipeline_provenance=0;aggregate_targets={}
    with closing(sqlite3.connect(state.resolve().as_uri()+'?mode=ro',uri=True)) as db, closing(sqlite3.connect(occurrences.resolve().as_uri()+'?mode=ro',uri=True)) as metadata:
        # Release the SQLite read cursor before slow FASTA verification so the
        # audit cannot block a concurrent retrieval writer for its full duration.
        tasks=db.execute('SELECT protein,status,records FROM tasks').fetchall()
        metadata.execute('CREATE TEMP TABLE requested(protein_id INTEGER PRIMARY KEY)')
        ids=[(int(p.removeprefix('Mgnify_MGYP')),) for p,_,_ in tasks]
        metadata.executemany('INSERT INTO requested VALUES (?)',ids);metadata.commit()
        searched_counts=dict(metadata.execute('SELECT protein_id,occurrences FROM requested CROSS JOIN searched USING(protein_id)'))
        payloads={}
        for number,payload in metadata.execute('SELECT protein_id,payload FROM requested CROSS JOIN occurrences USING(protein_id) ORDER BY protein_id'):
            payloads.setdefault(number,[]).append(payload)
        for protein,status,records in tasks:
            accession=protein.removeprefix('Mgnify_')
            if not accession.startswith('MGYP'):raise ValueError('Invalid MGnify protein: '+protein)
            number=int(accession[4:]);wanted=set();present=set()
            if number not in searched_counts:raise ValueError('Protein has not completed occurrence mapping: '+protein)
            rows=payloads.get(number,[])
            if searched_counts[number]!=len(rows):raise ValueError('Incomplete occurrence cache: '+protein)
            for payload in rows:
                row=json.loads(payload)
                location=dict(row,start=row['start_position'],end=row['end_position'])
                key=(number,)+mgnify_location_key(location);wanted.add(key)
                versions[key]=round(float(row['pipeline_version']),1)
                expected_lengths[key]=int(row['contig_length'])
            for record in json.loads(records):
                if aggregate_fasta is not None:
                    header=record['header'].split()[0]
                    fingerprint=(record['length'],record['sha256'])
                    if header in aggregate_targets and aggregate_targets[header]!=fingerprint:raise ValueError('Ambiguous aggregate FASTA header: '+header)
                    aggregate_targets[header]=fingerprint
                location=record.get('location')
                if not location:raise ValueError('Stored MGnify link lacks occurrence provenance: '+protein)
                key=(number,)+mgnify_location_key(location);present.add(key);links+=1
                if key in expected_lengths and record['length']!=expected_lengths[key]:
                    raise ValueError('Full contig length differs from occurrence metadata: '+protein)
                if not 1<=min(int(location['start']),int(location['end']))<=max(int(location['start']),int(location['end']))<=record['length']:
                    raise ValueError('Occurrence coordinates outside stored full contig: '+protein)
                if 'pipeline_version' not in location:missing_pipeline_provenance+=1
                elif key in versions and round(float(location['pipeline_version']),1)!=versions[key]:
                    raise ValueError('Stored pipeline version differs: '+protein)
                if verify_files:
                    path=Path(record['path'])
                    if str(path) not in checked_files:
                        with path.open() as inp:seqs=list(fasta_records(inp))
                        if len(seqs)!=1:raise ValueError('Expected one full contig per cached file: '+str(path))
                        sequence=seqs[0][1].upper();validate_nucleotide(sequence)
                        checked_files[str(path)]=(len(sequence),hashlib.sha256(sequence.encode()).hexdigest())
                    if checked_files[str(path)]!=(record['length'],record['sha256']):raise ValueError('Cached contig fingerprint differs: '+str(path))
            expected.update(wanted);stored.update(present)
            missing=wanted-present
            if missing:
                missing_proteins.append(protein);status_counts[status]=status_counts.get(status,0)+len(missing)
            if status=='downloaded' and missing:status_counts['incorrectly_marked_complete']=status_counts.get('incorrectly_marked_complete',0)+1
    aggregate_seen=set()
    if aggregate_fasta is not None:
        with aggregate_fasta.open() as inp:
            for header,sequence in fasta_records(inp):
                identifier=header.split()[0];sequence=sequence.upper();validate_nucleotide(sequence)
                if identifier in aggregate_seen:raise ValueError('Duplicate aggregate FASTA record: '+identifier)
                if aggregate_targets.get(identifier)!=(len(sequence),hashlib.sha256(sequence.encode()).hexdigest()):
                    raise ValueError('Aggregate FASTA record differs from saved state: '+identifier)
                aggregate_seen.add(identifier)
        if aggregate_seen!=set(aggregate_targets):raise ValueError('Aggregate FASTA is missing saved contigs')
    return dict(updated=now(),state=str(state.resolve()),occurrences=str(occurrences.resolve()),expected_occurrence_keys=len(expected),stored_links=links,
                stored_occurrence_keys=len(stored),missing_occurrences=len(expected-stored),missing_occurrence_proteins=len(missing_proteins),
                missing_by_task_status=status_counts,extra_occurrence_keys_not_in_release=len(stored-expected),
                verified_contig_files=len(checked_files),verified_aggregate_contigs=len(aggregate_seen),links_without_saved_pipeline_version=missing_pipeline_provenance,missing_keys=sorted(expected-stored),missing_proteins=missing_proteins)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--state',type=Path,required=True)
    parser.add_argument('--occurrences',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--verify-files',action='store_true')
    parser.add_argument('--aggregate-fasta',type=Path,help='Validate every exported full-contig record against saved length and SHA256')
    args=parser.parse_args();result=audit(args.state,args.occurrences,args.verify_files,args.aggregate_fasta)
    args.output.parent.mkdir(parents=True,exist_ok=True);write_json(args.output,result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('missing_keys','missing_proteins')}))


if __name__=='__main__':main()
