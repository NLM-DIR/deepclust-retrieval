#!/usr/bin/env python3
"""Audit cached nucleotide recovery for exact-accession shared search hits."""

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
import io
import json
from pathlib import Path
import sqlite3

from scripts.deepclust.common.nucleotide_common import SOURCES, fasta_records, validate_nucleotide, now, source_of


def fingerprint(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def hits(path, cutoff):
    with Path(path).open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if any(not 0 <= float(r['evalue']) <= cutoff for r in rows):
        raise ValueError('Input contains invalid or out-of-cutoff hits')
    return {r['sseqid'] for r in rows}


def summarize(proteins, observations, full_kinds, read_kinds):
    result = dict(selected_proteins=len(proteins))
    recovered = set(); full = set(); records = set(); full_records = set()
    read_records = set(); statuses = Counter(); reasons = Counter(); kinds = defaultdict(set)
    record_proteins = defaultdict(set)
    for protein in sorted(proteins):
        item = observations[protein]; statuses[item['status']] += 1
        if not item['records']:
            reasons[item['reason'] or item['status']] += 1
        for record in item['records']:
            key = (record['id'], record['sha256'])
            kind = record['kind']; records.add(key); recovered.add(protein)
            kinds[kind].add(key); record_proteins[key].add(protein)
            if kind in full_kinds:
                full.add(protein); full_records.add(key)
            elif kind in read_kinds:
                read_records.add(key)
            else:
                raise ValueError('Unclassified sequence kind: ' + kind)
    result.update(proteins_with_any_nucleotide=len(recovered), proteins_with_full_record=len(full),
                  proteins_without_nucleotide=len(proteins-recovered),
                  proteins_without_full_record=len(proteins-full),
                  proteins_with_reads_only=len(recovered-full), unique_nucleotide_records=len(records),
                  unique_full_records=len(full_records), unique_reads=len(read_records),
                  status_counts=dict(statuses), unresolved_reasons=dict(reasons),
                  records_by_kind={k:len(v) for k,v in sorted(kinds.items())},
                  max_proteins_per_record=max(map(len, record_proteins.values()), default=0))
    return result


def refresh_img_cache(proteins, observations, cfg):
    """Check unresolved export rows against permanent verified mappings and DNA."""
    mapping=sqlite3.connect(Path(cfg['mapping_database']).resolve().as_uri()+'?mode=ro',uri=True)
    sequences=sqlite3.connect(Path(cfg['sequence_database']).resolve().as_uri()+'?mode=ro',uri=True)
    sequences.row_factory=sqlite3.Row
    digest=hashlib.sha256();checked=0;recovered=[]
    try:
        requested=sorted(p for p in proteins if not observations[p]['records'])
        by_protein=defaultdict(list)
        for start in range(0,len(requested),500):
            batch=requested[start:start+500]
            sql=("SELECT DISTINCT protein,taxon,contig,length FROM relationships INDEXED BY relationship_protein "
                 "WHERE provider='IMG' AND quality='verified' AND kind='original_scaffold' AND protein IN ("+
                 ','.join('?' for _ in batch)+') ORDER BY protein,taxon,contig,length')
            for protein,taxon,contig,length in mapping.execute(sql,batch):
                by_protein[protein].append((taxon,contig,length))
        for protein in requested:
            item=observations[protein]
            checked+=1
            links=by_protein[protein]
            digest.update(json.dumps([protein,links]).encode())
            for taxon,contig,length in links:
                rows=sequences.execute('SELECT * FROM contigs WHERE taxon=? AND scaffold=? AND length=? '
                                       'ORDER BY sequence_sha256',(taxon,contig,length)).fetchall()
                if len({r['sequence_sha256'] for r in rows})>1:
                    raise ValueError('Conflicting cached scaffold versions: '+protein)
                for r in rows:
                    digest.update(json.dumps(dict(r),sort_keys=True).encode())
                    path=Path(r['object_path'])
                    if not path.is_file():continue
                    from scripts.deepclust.common.fasta_storage import open_source
                    with open_source(path) as stream: raw=stream.read()
                    if len(raw)!=r['bytes'] or hashlib.sha256(raw).hexdigest()!=r['object_sha256']:
                        raise ValueError('Shared scaffold object checksum mismatch: '+protein)
                    records=list(fasta_records(io.StringIO(raw.decode())))
                    if len(records)!=1 or records[0][0]!=taxon+'|'+contig or len(records[0][1])!=length:
                        raise ValueError('Shared scaffold identity/length mismatch: '+protein)
                    seq=records[0][1];validate_nucleotide(seq)
                    if hashlib.sha256(seq.encode()).hexdigest()!=r['sequence_sha256']:
                        raise ValueError('Shared scaffold sequence checksum mismatch: '+protein)
                    record=dict(id=taxon+'|'+contig,sha256=r['sequence_sha256'],kind='full_original_source_scaffold')
                    if record not in item['records']:item['records'].append(record)
            if item['records']:
                item.update(status='recovered',reason='');recovered.append(protein)
    finally:
        mapping.close();sequences.close()
    return dict(configuration=cfg,unresolved_proteins_checked=checked,newly_recovered_proteins=recovered,
                selected_cache_rows_sha256=digest.hexdigest(),validation='Full cached FASTA identity, length, alphabet, object and sequence SHA-256')


def run(cfg):
    completion=json.loads(Path(cfg['representative_completion']).read_text())
    manifest=json.loads(Path(cfg['full_manifest']).read_text())
    summary=json.loads(Path(cfg['full_summary']).read_text())
    if completion['status']!='complete' or summary['status']!='complete' or summary['run_protocol']!='uniform-v1':
        raise ValueError('Completed uniform search receipts required')
    if completion['input_sha256']['query']!=manifest['query_sha256'] or completion['full_database_letters']!=manifest['full_database_letters']:
        raise ValueError('Query or statistical search space differs')
    if completion['original_cutoff']!=cfg['evalue'] or manifest['search_settings']['evalue']!=cfg['evalue']:
        raise ValueError('Search cutoff differs')
    if fingerprint(cfg['representative_hits'])!=completion['output_sha256'][Path(cfg['representative_hits']).name]:
        raise ValueError('Filtered representative output checksum mismatch')
    # The merge receipt fingerprints the headerless output. Check that the labeled
    # table has exactly that body, so labels cannot silently point at another run.
    with Path(cfg['full_hits']).open('rb') as stream:
        stream.readline(); body=hashlib.sha256(stream.read()).hexdigest()
    if body!=summary['sha256']:
        raise ValueError('Full-search output checksum mismatch')
    representative = hits(cfg['representative_hits'], cfg['evalue'])
    full = hits(cfg['full_hits'], cfg['evalue'])
    shared = representative & full
    groups = {s:{p for p in shared if source_of(p)==s} for s in SOURCES}
    observations = {}; snapshots = {}
    for source in SOURCES:
        if source == 'jgi':
            continue
        path = Path(cfg['provider_root']) / source / 'state.sqlite'
        db = sqlite3.connect(path.resolve().as_uri()+'?mode=ro', uri=True)
        digest = hashlib.sha256(); requested = sorted(groups[source])
        for start in range(0, len(requested), 500):
            batch = requested[start:start+500]
            sql = 'SELECT protein,status,detail,records FROM tasks WHERE protein IN ('+','.join('?' for _ in batch)+') ORDER BY protein'
            for protein,status,detail,payload in db.execute(sql,batch):
                digest.update(json.dumps([protein,status,detail,payload],ensure_ascii=False).encode())
                records = []
                for r in json.loads(payload):
                    saved = db.execute('SELECT sha256,length FROM contigs WHERE id=?',(r['nucleotide_id'],)).fetchone()
                    if not saved or saved != (r['sha256'],r['length']):
                        raise ValueError('Task/contig receipt mismatch: '+protein)
                    records.append(dict(id=r['nucleotide_id'],sha256=r['sha256'],kind=r['sequence_kind']))
                if (status=='downloaded') != bool(records):
                    raise ValueError('Task status/record mismatch: '+protein)
                reason = status
                if source=='agnostos' and not records:
                    reason = protein.split('_',2)[1]+': '+status
                observations[protein] = dict(status=status,reason=reason,records=records)
        db.close()
        snapshots[source] = dict(path=str(path),selected_task_rows_sha256=digest.hexdigest())
        print(source, len(requested), 'selected proteins audited', flush=True)
    with Path(cfg['img_export']).open() as stream:
        for r in csv.DictReader(stream,delimiter='\t'):
            protein = r['member_id']
            if protein not in groups['jgi']:
                continue
            item = observations.setdefault(protein,dict(status=r['retrieval_status'],reason=r['retrieval_reason'],records=[]))
            if r['retrieval_status']=='recovered':
                record = dict(id=r['retrieval_taxon']+'|'+r['retrieval_scaffold'],sha256=r['retrieval_sha256'],kind='full_original_source_scaffold')
                if record not in item['records']:
                    item['records'].append(record)
                item.update(status='recovered',reason='')
    if shared-set(observations):
        raise ValueError('Selected proteins absent from retrieval audit: '+str(sorted(shared-set(observations))[:10]))
    if cfg.get('img_shared_cache'):
        snapshots['img_shared_cache']=refresh_img_cache(groups['jgi'],observations,cfg['img_shared_cache'])
    # A later requested-only diagnosis refines failure reasons; never remove a
    # recovery or count an unverified diagnostic row as a recovered sequence.
    for path in cfg.get('img_diagnostic_tables',[]):
        with Path(path).open() as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                protein=row['member_id']
                if protein in groups['jgi'] and not observations[protein]['records'] and row['img_status']!='found':
                    observations[protein].update(status=row['img_status'],reason=row['img_reason'] or row['img_status'])
        snapshots.setdefault('img_diagnostics',[]).append(dict(path=path,sha256=fingerprint(path)))
    imgvr = set()
    with Path(cfg['imgvr_export']).open() as stream:
        for r in csv.DictReader(stream,delimiter='\t'):
            if (r['member_id'] in groups['jgi'] and r['imgvr_exported']=='1'
                    and r['imgvr_identifier_class'] in cfg['imgvr_exact_classes']
                    and r['imgvr_taxon_ambiguous']=='0' and r['imgvr_contig_ambiguous']=='0'):
                imgvr.add(r['member_id'])
    full_kinds = set(cfg['full_record_kinds']); read_kinds = set(cfg['read_kinds'])
    providers = {s:summarize(p,observations,full_kinds,read_kinds) for s,p in groups.items()}
    total = summarize(shared,observations,full_kinds,read_kinds)
    # Nucleotide identifiers are provider-scoped. Avoid claiming a cross-provider
    # sequence or accession deduplication that was not performed.
    for field in ['unique_nucleotide_records','unique_full_records','unique_reads']:
        total[field] = sum(v[field] for v in providers.values())
    total['records_by_kind']=dict(sum((Counter(v['records_by_kind']) for v in providers.values()),Counter()))
    total['max_proteins_per_record']=max(v['max_proteins_per_record'] for v in providers.values())
    audit = Path(cfg['protein_audit']); audit.parent.mkdir(parents=True,exist_ok=True)
    with gzip.open(audit,'wt') as stream:
        writer=csv.writer(stream,delimiter='\t');writer.writerow(['protein','provider','retrieval_status','reason','has_full_record','records_json'])
        for p in sorted(shared):
            item=observations[p]
            writer.writerow([p,source_of(p),item['status'],item['reason'],int(any(r['kind'] in full_kinds for r in item['records'])),json.dumps(item['records'],sort_keys=True)])
    if cfg.get('missing_proteins'):
        with gzip.open(cfg['missing_proteins'],'wt') as stream:
            writer=csv.writer(stream,delimiter='\t');writer.writerow(['protein','provider','reason','available_record_kinds'])
            for p in sorted(shared):
                item=observations[p];kinds={r['kind'] for r in item['records']}
                if not kinds & full_kinds:
                    writer.writerow([p,source_of(p),item['reason'] if not kinds else 'original_reads_only',';'.join(sorted(kinds))])
    return dict(updated=now(),scope='Exact accession intersection of member-filtered representative expansion and fresh full DIAMOND; no coverage filter.',
                configuration=cfg,representative_proteins=len(representative),full_search_proteins=len(full),
                shared_proteins=len(shared),representative_only=len(representative-full),full_only=len(full-representative),
                providers=providers,imgvr_subset=summarize(imgvr,observations,full_kinds,read_kinds),total=total,
                counting='Unique full protein accessions; nucleotide records deduplicated by provider, record ID and checksum. IMG/VR is a subset of IMG, not additive. Full catalogue records and untyped complete nucleotide records do not guarantee genomic host flanks.',
                verification='Read-only saved retrieval metadata and task/contig receipt consistency. Optional IMG shared-cache additions have full FASTA byte/hash validation. Other source FASTA bytes were not rehashed; no provider API request or translation.',
                input_sha256={k:fingerprint(cfg[k]) for k in ['representative_hits','full_hits','img_export','imgvr_export','representative_completion','full_manifest','full_summary']},
                script_sha256=fingerprint(__file__),provider_snapshots=snapshots,protein_audit_sha256=fingerprint(audit),
                missing_proteins_sha256=fingerprint(cfg['missing_proteins']) if cfg.get('missing_proteins') else None)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text());result=run(cfg)
    evidence=Path(cfg['evidence']);text=evidence.read_text();data=json.loads(text)
    key=cfg['evidence_key']
    if key in data['records']:
        raise ValueError('Evidence key already exists; use an explicit new snapshot key')
    marker='  "records": {\n'
    if text.count(marker)!=1:
        raise ValueError('Unexpected evidence formatting')
    entry='\n'.join('  '+line for line in json.dumps({key:result},indent=2).splitlines()[1:-1])+',\n'
    temporary=evidence.with_suffix('.json.tmp');temporary.write_text(text.replace(marker,marker+entry,1));temporary.replace(evidence)
    print(json.dumps(dict(total=result['total'],providers=result['providers'],imgvr_subset=result['imgvr_subset']),indent=2))


if __name__=='__main__':main()
