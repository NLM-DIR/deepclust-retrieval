"""Exact Metaclust AA -> project protein FASTA -> verified IMG original scaffold."""
if __package__ in (None, ''):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import fcntl
import json
from pathlib import Path
import re
import sqlite3
import time
import requests
from urllib.parse import parse_qs, urlencode, urlsplit

from scripts.deepclust.common.nucleotide_common import Unresolved, fasta_records, Client
from scripts.deepclust.providers.img.manage_img_restoration import authenticate
from scripts.deepclust.providers.img.img_scaffold_web import (
    ImgWeb, Page, safe_url, check_gene_identity, gene_taxon, scaffold_links,
    scaffold_length, selected_fasta)
from scripts.deepclust.providers.img.img_request_retry import configure


def parse_fd(protein):
    match = re.fullmatch(
        r'metaclust_all_([A-Za-z0-9_.-]+)_FD_(contig_\d+_\d+_length_(\d+)_multi_\d+_in_\d+_out_\d+)_(\d+)', protein)
    if not match:
        return None
    return dict(protein=protein, portal=match[1], original=match[2],
                encoded_length=int(match[3]), protein_suffix=match[4])


def discover_project(portal, client, cfg):
    url = cfg['portal_url'] + '?' + urlencode({'organism': portal})
    with client.request(url) as response:
        query = parse_qs(urlsplit(response.url).query).get('q', [''])[0]
    match = re.fullmatch(r'JGI_ID:`(\d+)`', query)
    if not match:
        raise Unresolved('metaclust_project_redirect_unresolved')
    url = cfg['inventory_url'] + '?' + urlencode(dict(q=query, t='advanced', api_version=2, x=50))
    inventory = client.json(url)
    if inventory.get('next_page'):
        raise Unresolved('metaclust_project_inventory_requires_pagination')
    taxa, descriptions, kinds, files = set(), set(), set(), {}
    for organism in inventory.get('organisms', []):
        for entry in organism.get('files', []):
            taxon = re.fullmatch(r'(\d{10})\.tar\.gz', entry.get('file_name', ''))
            if taxon:
                taxa.add(taxon[1])
            metadata = entry.get('metadata', {})
            value = metadata.get('gold_data', {}).get('display_name')
            if value:
                descriptions.add(value)
            value = metadata.get('final_deliv_project', {}).get('product_search_category')
            if value:
                kinds.add(value)
            if entry.get('file_name', '').endswith('.assembled.faa'):
                files[entry['_id']] = dict(file_id=entry['_id'], name=entry['file_name'],
                    size=entry['file_size'], md5=entry['md5sum'], status=entry.get('file_status'),
                    context=dict(organism_id=organism['id'],top_hit=organism['top_hit']['_id'],
                        file_id=entry['_id'],file_name=entry['file_name'],bytes=entry['file_size']))
    if len(taxa) != 1:
        raise Unresolved('metaclust_project_IMG_taxon_ambiguous_or_missing')
    if len(files) != 1:
        raise Unresolved('metaclust_project_protein_FASTA_ambiguous_or_missing')
    return dict(portal=portal, jgi_project_id=match[1], taxa=sorted(taxa),
        descriptions=sorted(descriptions), project_types=sorted(kinds), inventory_url=url,
        protein_file=next(iter(files.values())))


def input_sequences(proteins, paths):
    wanted = set(proteins)
    result = {}
    for path in paths:
        with Path(path).open() as stream:
            for header, sequence in fasta_records(stream):
                protein = header.split()[0]
                if protein in wanted:
                    if not sequence or (protein in result and result[protein] != sequence):
                        raise ValueError('Empty/conflicting supplied protein sequence: '+protein)
                    result[protein] = sequence
    return result


def streamed_lines(response, receipt):
    digest=hashlib.md5(); size=0; pending=b''
    for chunk in response.iter_content(1024*1024):
        digest.update(chunk);size+=len(chunk)
        lines=(pending+chunk).split(b'\n');pending=lines.pop()
        for line in lines:yield line.decode('ascii')+'\n'
    if pending:yield pending.decode('ascii')
    receipt.update(bytes=size,md5=digest.hexdigest())


def protein_hash(sequence):
    # Hash the source AA verbatim: no case change, stop removal or substitution.
    return hashlib.sha256(sequence.encode('ascii')).digest()


def populate_hash_index(db, records, receipt, source, cfg):
    """One transaction avoids rewriting the growing B-tree journal per small batch."""
    with db:
        db.execute('DELETE FROM proteins')
        db.execute('DELETE FROM receipt')
    count=0;batch=[]
    try:
        db.execute('BEGIN IMMEDIATE')
        for header,sequence in records:
            if not sequence:raise Unresolved('empty_project_protein_sequence')
            accession=header.split()[0]
            batch.append((protein_hash(sequence),accession));count+=1
            if len(batch)>=cfg['hash_insert_batch_size']:
                db.executemany('INSERT OR IGNORE INTO proteins VALUES (?,?)',batch)
                batch=[]
        db.executemany('INSERT OR IGNORE INTO proteins VALUES (?,?)',batch)
        if receipt['bytes']!=source['size'] or receipt['md5']!=source['md5']:
            raise Unresolved('project_protein_FASTA_checksum_or_size_mismatch')
        receipt.update(file_id=source['file_id'],file_name=source['name'],records_scanned=count,
                       source_FASTA_retained=False,hash_algorithm='SHA-256',
                       normalization='FASTA whitespace only; residues unchanged')
        db.execute('INSERT INTO receipt VALUES (?)',(json.dumps(receipt),))
        db.commit()
    except BaseException:
        db.rollback()
        raise


def lookup_hashes(db,sequences):
    return {p:[r[0] for r in db.execute('SELECT accession FROM proteins WHERE sha256=?',
                                      (protein_hash(seq),))] for p,seq in sequences.items()}


def scan_project_fasta(project, sequences, cfg):
    """Persist only accession/hash pairs, scoped to a checked project-file release."""
    f=project['protein_file']
    url=cfg['protein_download_url'].format(file_id=f['file_id'])
    version=hashlib.sha256((f['file_id']+':'+f['md5']+':'+str(f['size'])).encode()).hexdigest()
    directory=Path(cfg['protein_hash_cache']);directory.mkdir(parents=True,exist_ok=True)
    path=directory/(project['portal']+'.'+version[:16]+'.sqlite')
    with path.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        db=sqlite3.connect(path,timeout=cfg['cache_timeout_seconds'])
        try:
            db.execute('PRAGMA cache_size=-'+str(cfg['hash_cache_kib']))
            db.executescript('CREATE TABLE IF NOT EXISTS proteins(sha256 BLOB,accession TEXT,'
                'PRIMARY KEY(sha256,accession)) WITHOUT ROWID; CREATE TABLE IF NOT EXISTS receipt(payload TEXT);')
            saved=db.execute('SELECT payload FROM receipt').fetchone()
            if saved:
                receipt=json.loads(saved[0])
                if receipt['version']!=version or receipt['md5']!=f['md5'] or receipt['bytes']!=f['size']:
                    raise Unresolved('protein_hash_index_source_identity_conflict')
                receipt.update(index_path=str(path),index_reused=True)
                return lookup_hashes(db,sequences),receipt
            delays=cfg['retry_delays_seconds']
            for attempt in range(len(delays)+1):
                try:
                    receipt=dict(url=url,portal=project['portal'],version=version)
                    with requests.get(url,headers=authenticate(Path(cfg['token_file'])),
                                      timeout=tuple(cfg['timeout']),stream=True) as response:
                        response.raise_for_status()
                        populate_hash_index(db,fasta_records(streamed_lines(response,receipt)),receipt,f,cfg)
                    receipt.update(index_path=str(path),index_reused=False)
                    return lookup_hashes(db,sequences),receipt
                except (requests.RequestException,Unresolved):
                    if attempt==len(delays):raise
                    time.sleep(delays[attempt])
        finally:db.close()


def open_web(cfg):
    return configure(ImgWeb(cfg['base_url'], Path(cfg['cookie_file']), tuple(cfg['timeout']),
                            cfg['max_hops'], {}, cfg['request_interval']), cfg)


def verify_scaffold(web, gene, taxon, inp):
    url = web.base_url+'?'+urlencode(dict(section='MetaGeneDetail',page='metaGeneDetail',
                                       gene_oid=gene,taxon_oid=taxon,data_type='assembled'))
    body, final_url = web.request('get',url)
    page = Page(body)
    check_gene_identity(page,gene)
    if gene_taxon(page) != taxon:
        raise Unresolved('mapping_taxon_mismatch')
    verified = []
    for link in scaffold_links(page,final_url,taxon):
        scaffold = link['scaffold']
        url = web.base_url+'?'+urlencode(dict(section='MetaDetail',page='metaScaffoldDetail',
                                           taxon_oid=taxon,scaffold_oid=scaffold,data_type='assembled'))
        body, _ = web.request('get',url)
        detail = Page(body)
        fields = {r['cells'][0].rstrip(':'):r['cells'][1] for r in detail.rows if len(r['cells']) == 2}
        original = fields.get('Original Scaffold ID')
        if original != inp['original']:
            continue
        length = scaffold_length(detail)
        if length != inp['encoded_length'] or (link['length'] and link['length'] != length):
            raise Unresolved('metaclust_original_scaffold_length_conflict')
        verified.append(dict(img_gene_id=gene,scaffold_id=scaffold,taxon=taxon,length=length,
                             original_scaffold_id=original,scaffold_url=safe_url(url)))
    return verified


def map_project(project, inputs, sequences, cfg):
    from scripts.deepclust.retrieval.metadata_mapping import outcome, record, failure
    results = {}
    web = open_web(cfg)
    try:
        # Check actual browser authentication before downloading project proteins.
        body, _ = web.request('get',web.base_url)
        if not any(re.search(r'logout',link['href'],re.I) for link in Page(body).links):
            raise Unresolved('browser_auth_required')
        matches, receipt = scan_project_fasta(project,
            {i['protein']:sequences[i['protein']] for i in inputs},cfg)
        print(json.dumps(dict(portal=project['portal'],stage='protein_hash_matches',index_reused=receipt['index_reused'],
            records_scanned=receipt['records_scanned'],matches=matches)),flush=True)
        for inp in inputs:
            protein=inp['protein']; verified=[]; errors=[]
            for gene in matches[protein]:
                try:
                    verified.extend(verify_scaffold(web,gene,project['taxa'][0],inp))
                except Exception as exc:
                    errors.append(failure(exc))
            records = []
            for match in verified:
                evidence = dict(method='SHA256_AA_in_project_FASTA_and_official_original_scaffold_ID',
                    project=project,protein_file=receipt,
                    supplied_protein_sha256=hashlib.sha256(sequences[protein].encode()).hexdigest(),
                    exact_AA_candidates=matches[protein],translation_performed=False,**match)
                kind = ('full_transcript_contig' if any('metatranscriptom' in x.lower()
                    for x in project['project_types']) else 'full_original_source_scaffold')
                records.append(record(match['scaffold_id'],match['length'],kind,evidence,
                                      taxon=match['taxon'],assembly=project['jgi_project_id']))
            reason = ';'.join(sorted(set(errors))) or ('' if records else
                'exact_protein_sequence_not_in_project_FASTA' if not matches[protein] else
                'exact_AA_found_but_original_scaffold_not_verified')
            results[protein]=outcome(records,reason,complete=not errors)
            results[protein]['protein_search']=dict(receipt,matched_accessions=matches[protein])
    except Exception as exc:
        for inp in inputs:
            results.setdefault(inp['protein'],outcome(reason=failure(exc),complete=False))
    finally:
        web.session.close()
    return results


def map_batch(proteins, settings, client, *_):
    from scripts.deepclust.retrieval.metadata_mapping import outcome, failure
    path = settings.get('img_mapping_config')
    if not path:
        return {p:outcome(reason='metaclust_IMG_mapping_not_configured',complete=False) for p in proteins}
    cfg=json.loads(Path(path).read_text())
    if type(cfg['workers']) is not int or cfg['workers']<1:
        raise ValueError('Positive workers required')
    sequences=input_sequences(proteins,cfg['protein_fastas'])
    cache_path=Path(cfg['project_metadata_cache']);cache_path.parent.mkdir(parents=True,exist_ok=True)
    db=sqlite3.connect(cache_path,timeout=cfg['cache_timeout_seconds'])
    db.executescript('CREATE TABLE IF NOT EXISTS projects(portal TEXT PRIMARY KEY,payload TEXT);'
        'CREATE TABLE IF NOT EXISTS protein_scaffolds(protein TEXT,aa_sha256 TEXT,payload TEXT,'
        'PRIMARY KEY(protein,aa_sha256));')
    grouped=defaultdict(list);results={};jobs=[]
    try:
        for protein in proteins:
            inp=parse_fd(protein)
            if not inp:
                results[protein]=outcome(reason='metaclust_identifier_route_not_supported_by_IMG_mapper',complete=False)
            elif protein not in sequences:
                results[protein]=outcome(reason='supplied_protein_sequence_required',complete=False)
            else:
                digest=hashlib.sha256(sequences[protein].encode()).hexdigest()
                saved=db.execute('SELECT payload FROM protein_scaffolds WHERE protein=? AND aa_sha256=?',
                                 (protein,digest)).fetchone()
                if saved and json.loads(saved[0]).get('complete') and json.loads(saved[0]).get('records'):
                    results[protein]=json.loads(saved[0])
                else:
                    grouped[inp['portal']].append(inp)
        for portal,inputs in grouped.items():
            try:
                saved=db.execute('SELECT payload FROM projects WHERE portal=?',(portal,)).fetchone()
                project=json.loads(saved[0]) if saved else {}
                if not project.get('protein_file'):
                    project=discover_project(portal,client,cfg)
                    with db:db.execute('INSERT OR REPLACE INTO projects VALUES (?,?)',(portal,json.dumps(project)))
                jobs.append((project,inputs))
            except Exception as exc:
                for inp in inputs:results[inp['protein']]=outcome(reason=failure(exc),complete=False)
        with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
            futures=[pool.submit(map_project,p,rows,sequences,cfg) for p,rows in jobs]
            for future in as_completed(futures):
                values=future.result()
                for protein,value in values.items():
                    digest=hashlib.sha256(sequences[protein].encode()).hexdigest()
                    with db:db.execute('INSERT OR REPLACE INTO protein_scaffolds VALUES (?,?,?)',
                                      (protein,digest,json.dumps(value)))
                    results[protein]=value
                    print(json.dumps(dict(protein=protein,status=value['status'],reason=value['reason'],
                                          scaffolds=[r['nucleotide_id'] for r in value['records']])),flush=True)
    finally:
        db.close()
    return results


def download_scaffold(web, cache, row):
    taxon, scaffold, length=row['taxon'],row['nucleotide_id'],row['nucleotide_length']
    sequence=cache.get(taxon,scaffold,length)
    if sequence is None:
        fields=[('section','ScaffoldCart'),('export_type','fna-scaffold'),
                ('_section_ScaffoldCart_exportFasta','Export Data'),
                ('scaffold_oid',taxon+' assembled '+scaffold)]
        body,_=web.request('post',web.base_url,fields)
        sequence=selected_fasta(body,scaffold,taxon,length)
        if sequence is None:
            raise Unresolved('selected_scaffold_FASTA_not_returned')
        cache.put(taxon,scaffold,length,sequence,row['evidence']['scaffold_url'])
    return sequence


def main():
    from scripts.deepclust.common.script_config import ArgumentParser
    from scripts.deepclust.common.nucleotide_common import Runner
    from scripts.deepclust.providers.img.img_contig_cache import ContigCache
    from scripts.deepclust.retrieval.metadata_mapping import failure
    from types import SimpleNamespace
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--http-cache',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text())
    runner=Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.http_cache,accessions_only=True),'metaclust')
    runner.seed()
    proteins=[r[0] for r in runner.db.execute("SELECT protein FROM tasks WHERE status!='downloaded'") if parse_fd(r[0])]
    mapped=map_batch(proteins,dict(img_mapping_config=str(args.config)),runner.client)
    # All mapping is completed/checkpointed before any DNA export.
    cache=ContigCache(cfg['sequence_database'],cfg['sequence_objects'],cfg['cache_timeout_seconds'])
    web=open_web(cfg)
    try:
        for protein,value in mapped.items():
            records=[];errors=[]
            for row in value['records']:
                try:
                    sequence=download_scaffold(web,cache,row)
                    r=dict(nucleotide_id=row['nucleotide_id'],header=row['taxon']+'|'+row['nucleotide_id'],
                        sequence=sequence,source_url=row['evidence']['scaffold_url'],sequence_kind=row['sequence_kind'],
                        evidence=row['evidence'],taxon=row['taxon'],assembly=row['assembly'])
                    records.append(runner.store(r))
                except Exception as exc:errors.append(failure(exc))
            status=('downloaded' if records and not errors and value['complete'] else
                    'partial_occurrences' if records else
                    'sequence_unavailable' if value['records'] else 'mapping_unresolved')
            reason=';'.join(errors) or value['reason']
            with runner.db:runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                (status,reason,json.dumps(records),protein))
            print(json.dumps(dict(protein=protein,status=status,reason=reason)),flush=True)
        runner.export();runner.snapshot(running=False)
    finally:
        cache.close();web.session.close();runner.db.close();runner.client.session.close()


if __name__=='__main__':main()
