#!/usr/bin/env python3
"""Recover full cached MGnify parents from exact historical contig identifiers."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import csv
import hashlib
import itertools
import json
from pathlib import Path
import sqlite3

from scripts.deepclust.providers.mgnify.index_mgnify_legacy_headers import lookup
from scripts.deepclust.common.nucleotide_common import catalogue_record,validate_nucleotide,now,write_json
from scripts.deepclust.common.script_config import ArgumentParser


CODONS=dict(zip((''.join(c) for c in itertools.product('TCAG',repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def translation(location,sequence,expected,genetic_code):
    if genetic_code!=11:raise ValueError('Only explicit genetic code 11 is implemented')
    if location['caller']!='Prodigal':return dict(status='unsupported_gene_caller',matches=False)
    start,end=location['start'],location['end']
    if not 1<=start<=end<=len(sequence):raise ValueError('Legacy gene coordinates outside full contig')
    cds=sequence[start-1:end].upper().replace('U','T')
    if location['strand']==-1:cds=cds.translate(str.maketrans('ACGTURYSWKMBDHVN','TGCAAYRSWMKVHDBN'))[::-1]
    if len(cds)%3:return dict(status='incomplete_codon',matches=False)
    protein=''.join(CODONS.get(cds[i:i+3],'X') for i in range(0,len(cds),3))
    start_type=location['attributes'].get('start_type')
    if start_type and start_type!='Edge' and cds[:3]==start_type and protein:protein='M'+protein[1:]
    matches=protein.removesuffix('*')==expected.upper().removesuffix('*')
    return dict(status='matches' if matches else 'mismatch',matches=matches,translated_length=len(protein.removesuffix('*')),expected_length=len(expected.removesuffix('*')))


def select_contig(index,identifier,delimiters):
    exact=index.execute('SELECT id FROM records WHERE id=?',(identifier,)).fetchone()
    if exact:return exact[0],'exact_original_contig_id'
    candidates=set()
    for delimiter in delimiters:
        if not delimiter:raise ValueError('Empty contig-alias delimiter')
        prefix=identifier+delimiter
        candidates.update(row[0] for row in index.execute('SELECT id FROM records WHERE id>=? AND id<?',(prefix,prefix+'\uffff')))
    if len(candidates)==1:return next(iter(candidates)),'unique_original_contig_id_prefix'
    return None,'ambiguous_contig_alias' if candidates else 'legacy_contig_alias_not_in_fasta'


def recover(location,expected,assembly_index,policy,*,validate_translation=False):
    recovered=[];failures=[]
    for entry in assembly_index.get(location['assembly_accession'],[]):
        fasta=Path(entry['fasta']);path=Path(str(fasta)+'.index.sqlite')
        if not(fasta.exists() and path.exists()):continue
        with sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True) as index:
            identifier,evidence=select_contig(index,location['legacy_contig_id'],policy['alias_delimiters'])
            if not identifier:failures.append(dict(reason=evidence,analysis=entry['analysis']));continue
            header,sequence=catalogue_record(fasta,index,identifier);validate_nucleotide(sequence)
            if not 1<=location['start']<=location['end']<=len(sequence):
                failures.append(dict(reason='legacy_coordinates_outside_contig',analysis=entry['analysis']));continue
            check=dict(status='not_requested')
            if validate_translation:
                check=translation(location,sequence,expected,policy['genetic_code'])
            if validate_translation and not check['matches']:
                failures.append(dict(reason='legacy_translation_not_verified',analysis=entry['analysis'],translation=check));continue
            recovered.append(dict(nucleotide_id=identifier,header=header,sequence=sequence,
                                  source_url=entry['source_url'],analysis_accession=entry['analysis'],pipeline_version=entry['pipeline'],
                                  sequence_kind='full_assembly_contig',evidence='MGnify_legacy_gene_header_'+evidence,
                                  legacy_location=location,translation=check,metadata_release=location['release']))
    return recovered,failures


def run(config,proteins,index_cache,assembly_manifest,output,*,validate_translation=False):
    output.mkdir(parents=True,exist_ok=True)
    with proteins.open() as inp:requested=list(csv.DictReader(inp,delimiter='\t'))
    manifests=json.loads(assembly_manifest.read_text())['results'];assemblies={r['assembly']:r['indexed_files'] for r in manifests}
    all_records=[];diagnostics=[]
    for row in requested:
        protein=row['protein_id'].removeprefix('Mgnify_');metadata=lookup(index_cache,protein,config['release'],config['sources']);found=[];failed=[]
        for location in metadata['locations']:
            records,errors=recover(location,row.get('sequence',''),assemblies,config['policy'],validate_translation=validate_translation);found.extend(records);failed.extend(errors)
        unique={json.dumps([r['nucleotide_id'],r['legacy_location']],sort_keys=True):r for r in found}
        for record in unique.values():record['protein_id']=row['protein_id'];all_records.append(record)
        diagnostics.append(dict(protein_id=row['protein_id'],source_scans_complete=metadata['source_scans_complete'],unparsed_headers=metadata['unparsed_headers'],known_locations=len(metadata['locations']),retrieved_links=len(unique),failures=failed))
    folder=output/'contigs';folder.mkdir(exist_ok=True);unique={}
    with (output/'protein_to_contig.tsv').open('w') as handle:
        writer=csv.writer(handle,delimiter='\t',lineterminator='\n');writer.writerow(['protein_id','nucleotide_id','length','fasta_path','evidence','legacy_location','translation'])
        for record in all_records:
            sequence=record.pop('sequence').upper();digest=hashlib.sha256(sequence.encode()).hexdigest();identifier=record['nucleotide_id']
            if identifier in unique and unique[identifier]['sha256']!=digest:raise ValueError('Conflicting full contig sequences: '+identifier)
            target=folder/(hashlib.sha256(identifier.encode()).hexdigest()+'.fna')
            if target.exists():
                from scripts.deepclust.common.nucleotide_common import fasta_records
                with target.open() as inp:existing=list(fasta_records(inp))
                if len(existing)!=1 or existing[0][0].split()[0]!=identifier or hashlib.sha256(existing[0][1].upper().encode()).hexdigest()!=digest:raise ValueError('Conflicting cached recovery file: '+identifier)
            else:
                temporary=target.with_suffix('.partial')
                with temporary.open('w') as out:
                    out.write('>'+record['header']+'\n')
                    for start in range(0,len(sequence),80):out.write(sequence[start:start+80]+'\n')
                temporary.replace(target)
            record.update(length=len(sequence),sha256=digest,path=str(target));unique[record['nucleotide_id']]=record
            writer.writerow([record['protein_id'],record['nucleotide_id'],len(sequence),str(target),record['evidence'],json.dumps(record['legacy_location']),json.dumps(record['translation'])])
    with (output/'full_contigs.fna').open('wb') as out:
        for r in unique.values():
            with Path(r['path']).open('rb') as inp:
                for block in iter(lambda:inp.read(2**20),b''):out.write(block)
    summary=dict(completed=now(),requested_proteins=len(requested),proteins_with_records=len({r['protein_id'] for r in all_records}),full_contigs=len(unique),links=len(all_records),diagnostics=diagnostics,records=all_records,production_state_updated=False)
    write_json(output/'complete.json',summary);print(json.dumps({k:v for k,v in summary.items() if k not in ('diagnostics','records')}));return summary


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ['config','proteins','index-cache','assembly-manifest','output']:parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--validate-translation',action='store_true',help='Only when explicitly requested: validate CDS translation using the genetic_code in configuration')
    args=parser.parse_args();run(json.loads(args.config.read_text()),args.proteins,args.index_cache,args.assembly_manifest,args.output,validate_translation=args.validate_translation)


if __name__=='__main__':main()
