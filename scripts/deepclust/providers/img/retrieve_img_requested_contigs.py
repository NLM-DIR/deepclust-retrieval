#!/usr/bin/env python3
"""Retrieve full IMG contigs for supplied protein IDs by scanning cached sources.

Read-only source cache; no all-gene index, translation, downloads or sequence search.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import csv
import gzip
import hashlib
import json
import sqlite3
import time
import urllib.parse
from collections import defaultdict
from pathlib import Path

from scripts.deepclust.common.nucleotide_common import jgi_native, jgi_project, validate_nucleotide, now, write_json
from scripts.deepclust.common.script_config import ArgumentParser

EXTRA=['img_status','img_project','img_native_gene','img_gff_version','img_nucleotide_version',
       'img_contig_id','img_contig_length','img_contig_sha256','img_fasta_record_id',
       'img_source_gff','img_source_object','img_source_object_sha256','img_mapping_evidence','img_reason']


def source_open(path, mode):
    """Content-addressed objects have no suffix; detect gzip from its signature."""
    with Path(path).open('rb') as stream:
        compressed = stream.read(2) == b'\x1f\x8b'
    return gzip.open(path, mode) if compressed else Path(path).open(mode)


def annotation_matches(path, requested):
    needles=tuple(x.encode() for x in requested)
    matches=defaultdict(list)
    with source_open(path, 'rb') as f:
        for line in f:
            if not any(n in line for n in needles):continue
            fields=line.decode().rstrip('\r\n').split('\t')
            if len(fields)!=9 or fields[2]!='CDS':continue
            attrs=dict(x.split('=',1) for x in fields[8].split(';') if '=' in x)
            aliases=set()
            for key in ['ID','protein_id','locus_tag','Name']:
                aliases.update(urllib.parse.unquote(attrs.get(key,'')).split(','))
            for native in aliases & requested:
                item=dict(contig=fields[0],start=int(fields[3]),end=int(fields[4]),strand=fields[6],gff_row=line.decode().rstrip('\r\n'))
                if item not in matches[native]:matches[native].append(item)
    return dict(matches)


def full_records(path, requested):
    result={};header=None;parts=[];selected=False
    def publish():
        if not selected:return
        seq=''.join(parts);validate_nucleotide(seq);cid=header.split()[0]
        if cid in result:raise ValueError('Duplicate requested FASTA identifier: '+cid)
        result[cid]=dict(header=header,sequence=seq)
    with source_open(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                publish();header=line[1:].rstrip('\r\n');selected=header.split()[0] in requested;parts=[]
            elif selected:parts.append(line.strip())
            elif header is None and line.strip():raise ValueError('Source is not FASTA')
    publish();return result


def retrieve(cfg):
    if cfg.get('scaffold_column') and not cfg.get('taxon_column'):
        raise ValueError('Official scaffold retrieval requires a taxon column')
    work=Path(cfg['output']);work.mkdir(parents=True,exist_ok=True)
    inp=Path(cfg['input']);pairs=Path(cfg['source_pairs']);identity={'input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest(),'source_pairs_sha256':hashlib.sha256(pairs.read_bytes()).hexdigest(),'config':cfg}
    source_fingerprint=identity['source_pairs_sha256']
    if cfg.get('refresh_source_pairs',False):identity.pop('source_pairs_sha256')
    if (work/'request.json').exists() and json.loads((work/'request.json').read_text())!=identity:raise ValueError('Output request differs')
    write_json(work/'request.json',identity)
    with inp.open() as f:
        reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames;original=list(reader)
    if not fields or cfg['protein_column'] not in fields:raise ValueError('Protein column missing')
    if set(fields)&set(EXTRA):raise ValueError('Input columns conflict with output metadata')
    proteins={r[cfg['protein_column']] for r in original};groups=defaultdict(set);official=defaultdict(set)
    native_column=cfg.get('native_column',cfg['protein_column'])
    def row_key(row):
        native=jgi_native(row[native_column]);return jgi_project(native),native
    for r in original:
        project,native=row_key(r)
        if not project:raise ValueError('Explicit source project required: '+r[cfg['protein_column']])
        groups[project].add(native)
        if cfg.get('scaffold_column'):
            scaffold=r[cfg['scaffold_column']]
            if not scaffold:raise ValueError('Official original scaffold ID missing')
            official[(project,native)].add(scaffold)
    sources={p['project']:p for p in json.loads(pairs.read_text())};db=sqlite3.connect((Path(cfg['cache'])/'cache.sqlite').resolve().as_uri()+'?mode=ro',uri=True)
    for project in groups:
        if project not in sources:raise ValueError('No supplied cached source pair: '+project)
        source=sources[project]
        if source.get('unavailable_reason'):continue
        if cfg.get('taxon_column'):
            taxa={r[cfg['taxon_column']] for r in original if row_key(r)[0]==project}
            for taxon in taxa:
                alias=db.execute('SELECT project_key FROM aliases WHERE alias=?',(taxon,)).fetchone()
                if not alias or alias[0]!=source['project_key']:raise ValueError('Official taxon/source project mismatch')
        for role,column in [('gff','gff_version'),('nucleotide','nucleotide_version')]:
            row=db.execute("SELECT project_key,object_path,bytes,sha256,state,role FROM files WHERE version_key=?",(source[column],)).fetchone()
            if not row or row[0]!=source['project_key'] or row[4]!='complete' or row[5]!=role:raise ValueError('Source version not cached for expected project/role')
            if not Path(row[1]).is_file() or Path(row[1]).stat().st_size!=row[2]:raise ValueError('Cached source object missing or size changed')
            source[role]=dict(path=row[1],bytes=row[2],sha256=row[3])
    db.close();resolved={};records={};diagnostics={};started=time.monotonic()
    def report(stage,project=None):
        value=dict(updated=now(),stage=stage,project=project,requested_proteins=len(proteins),completed_projects=len(diagnostics),total_projects=len(groups),elapsed_seconds=round(time.monotonic()-started,3));write_json(work/'status.json',value);print(json.dumps(value),flush=True)
    for project,wanted in groups.items():
        source=sources[project]
        if source.get('unavailable_reason'):
            for native in wanted:resolved[(project,native)]=[dict(img_status='source_unavailable',img_project=project,img_native_gene=native,img_reason=source['unavailable_reason'])]
            diagnostics[project]=dict(unavailable_reason=source['unavailable_reason']);continue
        report('matching_requested_protein_ids',project)
        if cfg.get('scaffold_column'):
            matches={native:[dict(contig=cid) for cid in sorted(official[(project,native)])] for native in wanted}
        else:matches=annotation_matches(source['gff']['path'],wanted)
        contigs={x['contig'] for values in matches.values() for x in values};report('extracting_full_parent_contigs',project)
        fasta=full_records(source['nucleotide']['path'],contigs) if contigs else {}
        for native in wanted:
            rows=[]
            for match in matches.get(native,[]):
                cid=match['contig'];record=fasta.get(cid)
                if not record:
                    rows.append(dict(img_status='annotated_scaffold_not_in_source_FASTA',img_project=source['project_key'],img_native_gene=native,img_contig_id=cid,img_reason='Official requested scaffold absent from cached full FASTA'))
                    continue
                if 'start' in match and not 1<=match['start']<=match['end']<=len(record['sequence']):raise ValueError('Annotation coordinates exceed full contig: '+native)
                key=(source['project_key'],source['nucleotide_version'],cid);identifier='|'.join(key)
                sha=hashlib.sha256(record['sequence'].upper().encode()).hexdigest();records[identifier]=record
                rows.append(dict(img_status='found',img_project=source['project_key'],img_native_gene=native,img_gff_version=source['gff_version'],img_nucleotide_version=source['nucleotide_version'],img_contig_id=cid,img_contig_length=len(record['sequence']),img_contig_sha256=sha,img_fasta_record_id=identifier,img_source_gff=source['gff']['path'],img_source_object=source['nucleotide']['path'],img_source_object_sha256=source['nucleotide']['sha256'],img_mapping_evidence='exact_requested_ID_GFF_to_full_FASTA_record',img_reason=''))
                if cfg.get('scaffold_column'):rows[-1].update(img_mapping_evidence='official_original_scaffold_ID_and_taxon_to_full_FASTA_record',img_source_gff='',img_gff_version='')
            resolved[(project,native)]=rows or [dict(img_status='requested_id_not_in_source_annotation' if native not in matches else 'annotated_scaffold_not_in_source_FASTA',img_project=source['project_key'],img_native_gene=native,img_reason='Exact requested identifier/source relationship not resolved')]
        diagnostics[project]=dict(requested_ids=len(wanted),annotation_ids_found=len(matches),requested_scaffolds=len(contigs),full_scaffolds_found=len(fasta),matches=matches,missing_scaffold_ids=sorted(contigs-set(fasta)))
        write_json(work/'source_relationships.json',diagnostics);report('project_complete',project)
    with (work/'full_contigs.fna.partial').open('w') as f:
        for identifier,record in sorted(records.items()):
            f.write('>'+identifier+' original_header='+record['header']+'\n')
            for i in range(0,len(record['sequence']),80):f.write(record['sequence'][i:i+80]+'\n')
    found=set();row_count=0;unresolved_rows=0
    with (work/'protein_to_contig.tsv.partial').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields+EXTRA,delimiter='\t');writer.writeheader()
        for row in original:
            protein=row[cfg['protein_column']]
            for result in resolved[row_key(row)]:
                if cfg.get('scaffold_column') and result.get('img_contig_id') and result['img_contig_id']!=row[cfg['scaffold_column']]:continue
                writer.writerow(dict(row,**result));row_count+=1
                if result['img_status']=='found':found.add(protein)
                else:unresolved_rows+=1
    for name in ['full_contigs.fna','protein_to_contig.tsv']:(work/(name+'.partial')).replace(work/name)
    summary=dict(updated=now(),requested_proteins=len(proteins),found_proteins=len(found),unresolved_proteins=len(proteins-found),input_rows=len(original),mapping_rows=row_count,full_contigs=len(records),elapsed_seconds=round(time.monotonic()-started,3),cache_read_only=True,translation_performed=False)
    summary['source_pairs_sha256']=source_fingerprint
    summary['unresolved_mapping_rows']=unresolved_rows
    write_json(work/'source_relationships.json',diagnostics)
    write_json(work/'sources.json',sources)
    write_json(work/'summary.json',summary);report('complete' if not unresolved_rows else 'finished_with_unresolved');print(json.dumps(summary),flush=True);return summary


def main():
    p=ArgumentParser(source_id=__file__,description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();retrieve(json.loads(a.config.read_text()))

if __name__=='__main__':main()
