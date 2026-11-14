#!/usr/bin/env python3
"""Read-only MGnify, IMG and AGNOSTOS gap analysis for a shared-hit audit.

No downloads, translation, new indexes or production-state updates. Writes one
compressed diagnostic file and one summary; all inputs are explicitly configured.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3

from scripts.deepclust.providers.mgnify.index_mgnify_legacy_headers import parse_header, split_headers
from scripts.deepclust.providers.mgnify.recover_mgnify_legacy_cached import select_contig
from scripts.deepclust.common.nucleotide_common import catalogue_record, validate_nucleotide, jgi_native, jgi_project, now


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def read_tsv(path):
    with Path(path).open() as stream:return list(csv.DictReader(stream,delimiter='\t'))


def connect(path):
    return sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro',uri=True)


def mgnify(rows,cfg):
    wanted={r['protein'].removeprefix('Mgnify_') for r in rows}
    locations=defaultdict(list);unparsed=defaultdict(list);receipts=[]
    for item in cfg['header_files']:
        receipt=json.loads(Path(item['receipt']).read_text());count=0
        with Path(item['matches']).open() as stream:
            for line in stream:
                count+=1;protein,value=line.rstrip('\n').split('\t',1)
                if protein not in wanted:continue
                for header in split_headers(value):
                    try:location=parse_header(header)
                    except ValueError as error:unparsed[protein].append(str(error));continue
                    if location not in locations[protein]:locations[protein].append(location)
        if count!=receipt['scan']['matched_rows']:raise ValueError('Historical matched-row receipt differs')
        receipts.append(dict(path=item['receipt'],sha256=digest(item['receipt']),matches_sha256=digest(item['matches'])))
    manifest=json.loads(Path(cfg['assembly_manifest']).read_text())
    assemblies={r['assembly']:r['indexed_files'] for r in manifest['results']}
    byassembly=defaultdict(list)
    for protein,values in locations.items():
        for location in values:byassembly[location['assembly_accession']].append((protein,location))
    cached=set();matches=[];failures=[];resolved_locations=set();validated={}
    for assembly,values in sorted(byassembly.items()):
        for entry in assemblies.get(assembly,[]):
            fasta=Path(entry['fasta']);index=Path(str(fasta)+'.index.sqlite')
            if not fasta.is_file() or not index.is_file():continue
            db=connect(index)
            try:
                for protein,location in values:
                    cached.add(protein)
                    identifier,evidence=select_contig(db,location['legacy_contig_id'],cfg['alias_delimiters'])
                    if identifier:
                        length=db.execute('SELECT length FROM records WHERE id=?',(identifier,)).fetchone()[0]
                        if 1<=location['start']<=location['end']<=length:
                            record_key=(str(fasta),identifier)
                            if cfg['validate_cached_records'] and record_key not in validated:
                                header,sequence=catalogue_record(fasta,db,identifier);validate_nucleotide(sequence)
                                if header.split()[0]!=identifier or len(sequence)!=length:raise ValueError('Cached nucleotide identity/length mismatch')
                                validated[record_key]=dict(length=length,sha256=hashlib.sha256(sequence.upper().encode()).hexdigest())
                            resolved_locations.add((protein,json.dumps(location,sort_keys=True)))
                            matches.append(dict(protein=protein,assembly=assembly,contig=identifier,length=length,
                                                evidence=evidence,source_fasta=str(fasta),location=location,
                                                cached_sequence_validation=validated.get(record_key)));continue
                        evidence='coordinates_outside_contig'
                    failures.append(dict(protein=protein,assembly=assembly,expected=location['legacy_contig_id'],reason=evidence))
            finally:db.close()
    matched={m['protein'] for m in matches}
    all_locations={p for p in matched if all((p,json.dumps(loc,sort_keys=True)) in resolved_locations for loc in locations[p])}
    groups={'cached_identifier_and_coordinates_match':matched,
            'cached_assembly_identifier_not_resolved':cached-matched,
            'historical_header_but_no_cached_assembly':set(locations)-cached,
            'no_parsed_historical_header':wanted-set(locations)}
    assert sum(map(len,groups.values()))==len(wanted)
    summary=dict(requested=len(wanted),protein_groups={k:len(v) for k,v in groups.items()},
                 historical_assemblies=len(byassembly),unparsed_header_proteins=len(unparsed),
                 matched_locations=len(resolved_locations),matched_contigs=len({(m['assembly'],m['contig']) for m in matches}),
                 all_known_locations_index_matched_proteins=len(all_locations),
                 partially_index_matched_proteins=len(matched-all_locations),
                 validated_cached_full_records=len(validated),validated_cached_bases=sum(v['length'] for v in validated.values()),
                 mapping_evidence=dict(Counter(m['evidence'] for m in matches)),source_receipts=receipts,
                 interpretation='Exact historical header plus unique delimiter-qualified original contig ID. Optional validation reads complete cached DNA; no production export or state update.')
    details=dict(groups={k:sorted(v) for k,v in groups.items()},locations=locations,matches=matches,failures=failures,unparsed=unparsed)
    return summary,details


def img(rows,cfg):
    unknown=[r for r in rows if r['reason']=='taxon_not_in_official_catalogues']
    mapping=[r for r in rows if r['reason']=='mapping_unverified']
    classes=Counter();labels=defaultdict(set);byproject=Counter()
    for row in unknown:
        native=jgi_native(row['protein']);project=jgi_project(row['protein'])
        kind='loc' if native.startswith('loc_') else 'JGI' if native.startswith('JGI') else 'Ga' if native.startswith('Ga') else 'other_legacy'
        classes[kind]+=1
        if project:labels[kind].add(project);byproject[project]+=1
    cache=connect(cfg['project_cache']);catalogue=connect(cfg['catalogue'])
    known_projects={};candidate_prefixes=[]
    try:
        for project,count in Counter(jgi_project(r['protein']) for r in mapping).items():
            key=cache.execute('SELECT project_key FROM aliases WHERE alias=?',(project,)).fetchone()
            files=[] if not key else [dict(version=r[0],name=r[1],role=r[2],bytes=r[3]) for r in cache.execute("SELECT version_key,name,role,bytes FROM files WHERE project_key=? AND state='complete'",key)]
            known_projects[project]=dict(proteins=count,project_key=key[0] if key else None,files=files)
        for label in sorted(labels['Ga']):
            match=re.fullmatch(r'(Ga\d+)J\d+',label)
            if not match:continue
            row=catalogue.execute('SELECT gold_id,name,img_taxon_ids FROM analysis_projects WHERE gold_id=?',(match[1],)).fetchone()
            if row:candidate_prefixes.append(dict(legacy_label=label,proteins=byproject[label],gold_id=row[0],name=row[1],taxa=row[2],verified_crosswalk=False))
    finally:cache.close();catalogue.close()
    live=json.loads(Path(cfg['live_probe']).read_text())
    summary=dict(requested=len(rows),unknown_taxon_proteins=len(unknown),identifier_classes=dict(classes),
                 distinct_nonloc_project_labels=len(byproject),labels_by_class={k:len(v) for k,v in labels.items()},
                 known_taxon_projects=known_projects,unverified_compound_label_candidates=candidate_prefixes,live_probe=live)
    return summary,dict(unknown=unknown,mapping=mapping,legacy_labels=dict(byproject))


def agnostos(rows,cfg):
    hmp={r['protein']:re.search(r'SRS\d+',r['protein']).group() for r in rows if '_HMP_' in r['protein']}
    samples=set(hmp.values());coverage=json.loads(Path(cfg['aws_coverage']).read_text());missing=set(coverage['missing_samples'])
    available={r['sample_id'] for r in coverage['objects']}
    if samples-(missing|available):raise ValueError('HMP sample outside completed AWS inventory')
    if missing&available:raise ValueError('Conflicting AWS sample inventory')
    with Path(cfg['aws_alignments']).open() as stream:
        alignments=[r for r in csv.DictReader(stream,delimiter='\t') if r['protein_id'] in hmp]
    candidates={r['protein_id'] for r in alignments if r['sseqid']}
    identical={r['protein_id'] for r in alignments if r['pident'] and float(r['pident'])==100
               and int(r['qstart'])==1 and int(r['qend'])==int(r['qlen']) and int(r['length'])==int(r['qlen'])}
    hmasm=read_tsv(cfg['hmasm2_manifest']);hmasm_samples={r['sample_id'] for r in hmasm}
    ena=[r for r in read_tsv(cfg['ena_manifest']) if r['secondary_sample_accession'] in samples]
    groups={}
    for source in ['osd','malaspina']:
        proteins=[r['protein'] for r in rows if '_'+source+'_' in r['protein']]
        def sample(p):
            return p.split('_spades_contig-',1)[0].removeprefix('AGNOSTOS_osd_') if source=='osd' else p.split('_')[2]
        groups[source]=dict(proteins=len(proteins),samples=len({sample(p) for p in proteins}),by_sample=dict(Counter(sample(p) for p in proteins)))
    available_proteins={p for p,s in hmp.items() if s in available}
    summary=dict(requested=len(rows),hmp=dict(proteins=len(hmp),samples=len(samples),
        older_aws_samples=len(samples-missing),older_aws_proteins=len(available_proteins),
        missing_aws_samples=len(samples&missing),missing_aws_proteins=len(set(hmp)-available_proteins),
        missing_samples_with_hmasm2_manifest=len(samples&missing&hmasm_samples),
        proteins_with_existing_similarity_candidates=len(candidates),proteins_with_full_query_identical_hsp=len(identical),
        older_aws_proteins_without_candidate=len(available_proteins-candidates),
        newer_ena_alternative_samples=len(ena),newer_ena_alternative_proteins=sum(s in {r['secondary_sample_accession'] for r in ena} for s in hmp.values())),
        osd=groups['osd'],malaspina=groups['malaspina'],gos_reads=sum(r['reason']=='downloaded' or r['retrieval_status']=='downloaded' for r in rows),
        interpretation='Existing similarity candidates and newer assemblies do not establish the original AGNOSTOS parent. No new alignment or translation.')
    return summary,dict(hmp_samples=hmp,ena_alternatives=ena,candidate_proteins=sorted(candidates),full_query_identical_hsp_proteins=sorted(identical))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.config.read_text())
    with gzip.open(cfg['shared_audit'],'rt') as stream:rows=[r for r in csv.DictReader(stream,delimiter='\t') if r['has_full_record']=='0']
    summary={};details={}
    for source,func in [('mgnify',mgnify),('jgi',img),('agnostos',agnostos)]:
        summary[source],details[source]=func([r for r in rows if r['provider']==source],cfg[source]);print(source,json.dumps(summary[source]),flush=True)
    output=Path(cfg['output']);output.mkdir(parents=True,exist_ok=True)
    with gzip.open(output/'details.json.gz','wt') as stream:json.dump(details,stream)
    result=dict(analyzed=now(),configuration=cfg,summary=summary,shared_audit_sha256=digest(cfg['shared_audit']),
                script_sha256=digest(__file__),details_sha256=digest(output/'details.json.gz'),production_state_updated=False,translation_performed=False)
    (output/'summary.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
