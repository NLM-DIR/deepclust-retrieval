#!/usr/bin/env python3
"""Resolve Metaclust UniParc accessions through official GenBank protein links."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import fcntl
import hashlib
import io
import json
from pathlib import Path
import re
from types import SimpleNamespace
import urllib.parse
import xml.etree.ElementTree as ET

from scripts.deepclust.common.nucleotide_common import Client, Runner, fasta_records, now, nucleotide_accession, nucleotide_text, write_json


EFETCH = source_setting(__file__, 'EFETCH')


def fetch_url(accessions, kind):
    return EFETCH+urllib.parse.urlencode(dict(db='protein',id=','.join(accessions),
        rettype='gb' if kind=='xml' else 'ipg',retmode='xml' if kind=='xml' else 'text',
        tool='deepclust_contigs',email=source_setting('nucleotide_common.py','CONTACT_EMAIL')))


def parse_protein_links(text):
    """Return versioned protein records and all explicit coded_by accessions."""
    root = ET.fromstring(text)
    result = {}
    for record in root.findall('.//GBSeq'):
        accession = record.findtext('GBSeq_accession-version')
        if not accession:
            continue
        coded = [q.findtext('GBQualifier_value','') for q in record.findall('.//GBQualifier')
                 if q.findtext('GBQualifier_name')=='coded_by']
        ids = sorted(set(re.findall(r'([A-Z][A-Z_]*\d+(?:\.\d+)?):',','.join(coded))))
        result[accession] = dict(sequence=record.findtext('GBSeq_sequence','').upper(),
                                 nucleotide_ids=ids,coded_by=coded)
    return result


def parse_ipg(text):
    if not text.strip():
        return {}
    reader = csv.DictReader(io.StringIO(text),delimiter='\t')
    if not {'Protein','Nucleotide Accession'}.issubset(reader.fieldnames or []):
        raise ValueError('Unexpected NCBI IPG response schema')
    result = {}
    for row in reader:
        accession = row.get('Nucleotide Accession','').strip()
        protein = row.get('Protein','').strip()
        # Patent IPG rows can exist without a nucleotide relationship.
        if accession and accession.upper() not in {'N/A', 'NA', '-', 'NONE', 'NULL'} and protein:
            result.setdefault(protein, {})[accession] = row
    return result


def ncbi_protein_references(refs):
    """NCBI-readable references; callers must also retain the complete source list."""
    accepted = {}
    for ref in refs:
        database = ref['database']; accession = ref['id']
        if database == 'PRF':
            if not re.fullmatch(r'\d+[A-Z]+', accession):
                continue
        elif database in {'RefSeq', 'EMBL', 'EMBLWGS', 'EMBL WGS', 'USPTO'}:
            if not re.fullmatch(r'(?:[A-Z]{1,6}_?)\d+(?:\.\d+)?', accession):
                continue
            if '.' not in accession and ref.get('version'):
                accession += '.' + str(ref['version'])
        else:
            continue
        accepted[accession] = ref
    return accepted


def export_hits(runner):
    extra = ['metaclust_status','metaclust_nucleotide_id','metaclust_nucleotide_length',
             'metaclust_sequence_kind','metaclust_evidence','metaclust_source_url']
    inp = runner.directory/'hits.tsv'
    if not inp.exists():
        return
    partial = runner.directory/'hits_with_nucleotides.tsv.partial'
    with inp.open() as handle, partial.open('w') as output:
        reader = csv.DictReader(handle,delimiter='\t')
        if set(extra)&set(reader.fieldnames):
            raise ValueError('Output column collision')
        writer = csv.DictWriter(output,fieldnames=reader.fieldnames+extra,delimiter='\t',lineterminator='\n')
        writer.writeheader()
        for row in reader:
            status, records = runner.db.execute('SELECT status,records FROM tasks WHERE protein=?',
                                                (row['member_id'],)).fetchone()
            for record in json.loads(records) or [{}]:
                writer.writerow(dict(row,metaclust_status=status,
                    metaclust_nucleotide_id=record.get('nucleotide_id',''),
                    metaclust_nucleotide_length=record.get('length',''),
                    metaclust_sequence_kind=record.get('sequence_kind',''),
                    metaclust_evidence=record.get('evidence',''),
                    metaclust_source_url=record.get('source_url','')))
    partial.replace(runner.directory/'hits_with_nucleotides.tsv')


def verify_patric_scaffold(feature, sequence, expected):
    if feature.get('aa_sequence_md5','').lower()!=hashlib.md5(expected.rstrip('*').encode()).hexdigest():
        raise ValueError('BV-BRC feature does not match the UniParc protein')
    start,end = int(feature['start']),int(feature['end'])
    if len(feature.get('segments',[]))>1 or start<1 or end<start or end>len(sequence):
        raise ValueError('Unsupported or invalid BV-BRC feature coordinates')
    cds = sequence.upper()[start-1:end]
    if feature['strand']=='-':
        cds = cds.translate(str.maketrans('ACGTRYMKSWBDHVN','TGCAYRKMSWVHDBN'))[::-1]
    # BV-BRC hashes source DNA in lower case; other releases may use upper case.
    hashes = {hashlib.md5(cds.encode()).hexdigest(),hashlib.md5(cds.lower().encode()).hexdigest()}
    if feature['na_sequence_md5'].lower() not in hashes:
        raise ValueError('BV-BRC full scaffold failed original CDS checksum validation')


def patric_links(runner,client):
    rows = runner.db.execute("SELECT protein,expected FROM tasks WHERE protein LIKE 'metaclust_all_UPI%' AND status!='downloaded' ORDER BY priority").fetchall()
    for protein,expected in rows:
        upi = protein.removeprefix('metaclust_all_')
        refs_url = 'https://rest.uniprot.org/uniparc/'+upi+'/databases/stream?format=json'
        errors = []
        records = {}
        try:
            entry = client.json('https://rest.uniprot.org/uniparc/'+upi+'.json')
            if expected is None:expected=entry['sequence']['value']
            if entry.get('uniParcId')!=upi or entry['sequence']['value'].rstrip('*')!=expected.rstrip('*'):
                raise ValueError('UniParc sequence mismatch')
            refs = client.json(refs_url)['results']
            ids = sorted({x['id'] for x in refs if x['database'] in ['PATRIC','SEED']
                          and re.fullmatch(r'fig\|\d+\.\d+\.peg\.\d+',x['id'])})
            for identifier in ids:
                try:
                    query = 'eq(patric_id,'+urllib.parse.quote(identifier,safe='')+')'
                    url = 'https://www.bv-brc.org/api/genome_feature/?'+query+'&limit(2)&http_accept=application/json'
                    features = client.json(url)
                    if len(features)!=1 or features[0].get('patric_id')!=identifier:
                        raise ValueError('Original BV-BRC feature missing or ambiguous')
                    feature = features[0]
                    query = 'eq(genome_id,'+feature['genome_id']+')&eq(accession,'+feature['accession']+')'
                    info_url = 'https://www.bv-brc.org/api/genome_sequence/?'+query+'&limit(2)&http_accept=application/json'
                    info = client.json(info_url)
                    if len(info)!=1:
                        raise ValueError('BV-BRC parent scaffold missing or ambiguous')
                    dna_url = info_url
                    if info[0].get('sequence'):
                        sequence = info[0]['sequence'].upper()
                        header = feature['accession']+' '+info[0].get('description','')
                    else:
                        dna_url = 'https://www.bv-brc.org/api/genome_sequence/?'+query+'&limit(2)&http_accept=application/dna%2Bfasta'
                        fasta = list(fasta_records(io.StringIO(nucleotide_text(client, dna_url))))
                        if len(fasta)!=1:
                            raise ValueError('BV-BRC full scaffold FASTA missing or ambiguous')
                        header,sequence = fasta[0]
                    if len(sequence)!=int(info[0]['length']):
                        raise ValueError('BV-BRC full scaffold length mismatch')
                    verify_patric_scaffold(feature,sequence,expected)
                    key = 'BV-BRC|'+feature['genome_id']+'|'+feature['accession']
                    if key not in records:
                        records[key] = runner.store(dict(nucleotide_id=key,header=key+' '+header,sequence=sequence,
                            sequence_kind='full_original_source_scaffold',source_url=dna_url,
                            evidence='UniParc_PATRIC_exact_gene_parent_scaffold_CDS_checksum',
                            uniparc_id=upi,patric_id=identifier,feature_url=url,parent_metadata_url=info_url,
                            original_contig_id=feature['accession'],feature=feature))
                except Exception as error:
                    errors.append(dict(patric_id=identifier,error=repr(error)))
            if records:
                runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                                  ('downloaded',json.dumps(errors) if errors else '',json.dumps(list(records.values())),protein))
                runner.db.commit()
                print(now(),'PATRIC original scaffold retrieved',protein,flush=True)
            elif ids:
                runner.db.execute('UPDATE tasks SET detail=? WHERE protein=?',(json.dumps(dict(patric_errors=errors)),protein))
                runner.db.commit()
        except Exception as error:
            print(now(),'PATRIC link unresolved',protein,type(error).__name__,flush=True)


def resolve(args):
    args.cache.mkdir(parents=True,exist_ok=True)
    client = Client(args.cache)
    runner = Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache), 'metaclust')
    runner.seed()
    requested = runner.db.execute("SELECT protein,expected FROM tasks WHERE protein LIKE 'metaclust_all_UPI%' AND status!='downloaded' ORDER BY priority").fetchall()
    mappings = {}
    evidence = {}
    issues = {}
    accession_sequences = {}
    for index,(protein,expected) in enumerate(requested,1):
        upi = protein.removeprefix('metaclust_all_')
        url = 'https://rest.uniprot.org/uniparc/'+upi+'.json'
        try:
            entry = client.json(url)
            if expected is None:expected=entry['sequence']['value']
            accession_sequences[protein]=expected
            if entry.get('uniParcId')!=upi or entry['sequence']['value'].rstrip('*')!=expected.rstrip('*'):
                raise ValueError('UniParc accession sequence differs from input')
            # Streaming cross-references avoids truncating entries with many links.
            refs_url = 'https://rest.uniprot.org/uniparc/'+upi+'/databases/stream?format=json'
            refs = client.json(refs_url)['results']
            accepted = ncbi_protein_references(refs)
            mappings[protein] = sorted(accepted)
            evidence[protein] = dict(uniparc_url=url,cross_references_url=refs_url,
                                      cross_references=accepted,source_references=refs,expected=expected)
        except Exception as error:
            issues[protein] = dict(stage='uniparc_cross_references',error=type(error).__name__,detail=str(error))
        if index%10==0 or index==len(requested):
            print(now(),'UniParc entries mapped',index,'/',len(requested),flush=True)
    proteins = sorted({x for values in mappings.values() for x in values})
    links = {}
    ipg = {}
    errors = []
    # Public IPG first, then coded_by; retain the union of both routes.
    for offset in range(0,len(proteins),20):
        batch = proteins[offset:offset+20]
        try:
            found = parse_ipg(client.text(fetch_url(batch,'ipg')))
            for protein in batch:
                if protein in found:
                    ipg[protein] = found[protein]
        except Exception as error:
            errors.append(dict(stage='genbank_ipg',accessions=batch,error=repr(error)))
    for offset in range(0,len(proteins),20):
        batch = proteins[offset:offset+20]
        try:
            links.update(parse_protein_links(client.text(fetch_url(batch,'xml'))))
        except Exception as error:
            errors.append(dict(stage='genbank_protein',accessions=batch,error=repr(error)))
        print(now(),'GenBank protein records queried',min(offset+20,len(proteins)),'/',len(proteins),flush=True)
    for index,(protein,expected) in enumerate(requested,1):
        records = {}
        expected=accession_sequences.get(protein,expected)
        row_errors = []
        for accession in mappings.get(protein,[]):
            link = links.get(accession,{})
            if expected is not None and link.get('sequence') and link['sequence'].rstrip('*')!=expected.rstrip('*'):
                row_errors.append(dict(protein_accession=accession,error='GenBank sequence version mismatch'))
                continue
            nucleotide_ids = sorted(set(link.get('nucleotide_ids',[])) | set(ipg.get(accession,{})))
            for nucleotide_id in nucleotide_ids:
                try:
                    record = nucleotide_accession(client,nucleotide_id)
                    methods = (["IPG"] if nucleotide_id in ipg.get(accession,{}) else []) + (["coded_by"] if nucleotide_id in link.get('nucleotide_ids',[]) else [])
                    record.update(evidence='UniParc_official_protein_xref_NCBI_'+'_and_'.join(methods),
                                  protein_accession=accession,uniparc_id=protein.removeprefix('metaclust_all_'),
                                  protein_record_url=fetch_url([accession],'xml'),
                                  uniparc_cross_reference=evidence[protein]['cross_references'][accession])
                    if record['nucleotide_id'] not in records:
                        records[record['nucleotide_id']] = runner.store(record)
                except Exception as error:
                    row_errors.append(dict(protein_accession=accession,nucleotide_id=nucleotide_id,error=repr(error)))
        if records:
            status,detail = 'downloaded',json.dumps(dict(unresolved_links=row_errors)) if row_errors else ''
            runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                              (status,detail,json.dumps(list(records.values())),protein))
        else:
            status = 'needs_verified_source_mapping' if protein in mappings else 'source_mapping_error'
            refs = evidence.get(protein,{}).get('source_references',[])
            detail = json.dumps(dict(issue=issues.get(protein),cross_references=mappings.get(protein,[]),
                source_references=refs,source_databases=sorted({r['database'] for r in refs}),
                reason='No automatic nucleotide link; preserved source references require follow-up',errors=row_errors))
            runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',(status,detail,'[]',protein))
        runner.db.commit()
        if index%5==0 or index==len(requested):
            runner.snapshot()
    write_json(args.root/'metaclust/uniparc_genbank_mapping.json',dict(updated=now(),input_root=str(args.root),
        mappings=mappings,evidence=evidence,issues=issues,genbank_batch_errors=errors))
    patric_links(runner,client)
    runner.export()
    export_hits(runner)
    runner.snapshot(running=False)
    runner.db.close()
    client.session.close()


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--patric-only',action='store_true')
    args = parser.parse_args()
    with (args.root/'metaclust/worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args.patric_only:
            runner = Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache),'metaclust')
            patric_links(runner,Client(args.cache))
            runner.export()
            export_hits(runner)
            runner.snapshot(running=False)
        else:
            resolve(args)


if __name__ == '__main__':
    main()
