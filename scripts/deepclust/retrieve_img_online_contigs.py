#!/usr/bin/env python3
"""Resolve supplied IMG proteins through official pages with bounded transient retries."""
import argparse
import csv
import fcntl
import hashlib
import io
import json
import os
from pathlib import Path
import sqlite3
import time
from urllib.parse import urlencode

from img_scaffold_web import ImgWeb, Page, check_gene_identity, scaffold_links
from img_scaffold_cart import prepare_cart
from img_request_retry import configure
from img_mapping_cache import MappingCache
from img_contig_cache import ContigCache
from download_img_scaffold_cart import export_existing, verify_saved
from nucleotide_common import fasta_records, validate_nucleotide, write_json, now, Unresolved


def cached_sequence(db, cache, entry):
    taxon = entry['taxon']
    if taxon not in cache:
        rows = db.execute('select project_key from aliases where alias=?', (taxon,)).fetchall()
        cache[taxon] = []
        for (key,) in rows:
            cache[taxon].extend((key, dict(r)) for r in db.execute(
                "select version_key,object_path,bytes from files where project_key=? "
                "and state='complete' and role in ('nucleotide','selected_nucleotide')", (key,)))
    sequences = set()
    for key, source in cache[taxon]:
        record = db.execute('select offset,bytes,length from sequences where project_key=? '
            'and nucleotide_version=? and contig_id=?',
            (key, source['version_key'], entry['scaffold'])).fetchone()
        if not record or record['length'] != entry['length']:
            continue
        path = Path(source['object_path'])
        if not path.is_file() or path.stat().st_size != source['bytes']:
            continue
        with path.open('rb') as f:
            f.seek(record['offset'])
            records = list(fasta_records(io.StringIO(f.read(record['bytes']).decode())))
        if len(records) != 1 or records[0][0].split()[0] != entry['scaffold'] or len(records[0][1]) != entry['length']:
            raise ValueError('Cached full-contig identity/length failed validation')
        validate_nucleotide(records[0][1])
        sequences.add(records[0][1].upper())
    if len(sequences) > 1:
        raise ValueError('Conflicting cached sequences for the same official scaffold')
    return next(iter(sequences)) if sequences else None


def run(cfg):
    out = Path(cfg['output']); out.mkdir(parents=True, exist_ok=True)
    lock = (out / 'worker.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state = dict(started=now(), mapped_proteins=0, recovered_proteins=0,
                 cached_contigs=0, downloaded_contigs=0, full_contigs=0)
    def report(stage):
        state.update(stage=stage, updated=now())
        write_json(out / 'status.json', state)
        print(json.dumps(state), flush=True)
    mapping_cache=None;sequence_cache=None
    try:
        mapping_cache=MappingCache(cfg['mapping_cache'],cfg['mapping_cache_timeout_seconds'])
        sequence_cache=ContigCache(cfg['scaffold_cache_database'],cfg['scaffold_cache_objects'],cfg['cache_timeout_seconds'])
        if (out / 'request.json').exists():
            raise ValueError('Output already has a request; refusing an implicit restart')
        write_json(out / 'request.json', dict(config=cfg,
            input_sha256=hashlib.sha256(Path(cfg['input']).read_bytes()).hexdigest()))
        with Path(cfg['input']).open() as f:
            inputs = list(csv.DictReader(f, delimiter='\t'))
        if len(inputs) != cfg['protein_count'] or len({r['protein'] for r in inputs}) != len(inputs):
            raise ValueError('Input must contain exactly the configured number of distinct proteins')
        state['requested_proteins'] = len(inputs)
        settings = json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        web = configure(ImgWeb(cfg['base_url'], Path(cfg['cookie_file']), tuple(cfg['timeout']),
                     cfg['max_hops'], settings, cfg['request_interval']),cfg)
        db = sqlite3.connect(Path(cfg['cache_database']).resolve().as_uri()+'?mode=ro', uri=True)
        db.row_factory = sqlite3.Row
        versions, entries, sequences = {}, {}, {}
        previous = {}
        for name in cfg['cached_result_fastas']:
            with Path(name).open() as f:
                for header, seq in fasta_records(f):
                    key = header.split()[0]
                    validate_nucleotide(seq)
                    if key in previous and previous[key] != seq.upper():
                        raise ValueError('Conflicting previously retrieved full scaffolds')
                    previous[key] = seq.upper()
        batchdir = out / 'batches'; batchdir.mkdir()
        mappings = (out / 'protein_to_contig.jsonl').open('a')
        report('mapping_and_retrieving')
        for start in range(0, len(inputs), cfg['batch_size']):
            pending, batchrows = {}, []
            for row in inputs[start:start+cfg['batch_size']]:
                state['current_protein'] = row['protein']; report('mapping')
                query = dict(settings['numeric_gene_query'] if row['native'].isdigit() else settings['metagenome_gene_query'])
                query = {k: str(v).format(taxon=row['taxon'], gene=row['native']) for k,v in query.items()}
                saved=mapping_cache.lookup(row['taxon'],row['native'])
                if saved:
                    links,url=saved['links'],saved['source']
                else:
                    text, url = web.request('get', web.base_url+'?'+urlencode(query))
                    page = Page(text); check_gene_identity(page, row['native'])
                    links = scaffold_links(page, url, row['taxon'])
                mapping_cache.remember(row,links,url,verified_now=saved is None)
                for link in links:
                    if not link['length'] or link['length'] <= 0:
                        raise ValueError('Official mapping omitted the full scaffold length')
                    e = dict(link, taxon=row['taxon'], genome_name='',
                             selection=row['taxon']+' assembled '+link['scaffold'])
                    key = e['taxon']+'|'+e['scaffold']
                    if key in entries and entries[key]['length'] != e['length']:
                        raise ValueError('Official mappings disagree about full scaffold length')
                    entries[key] = e
                    if key not in sequences and key not in pending:
                        seq = sequence_cache.get(e['taxon'],e['scaffold'],e['length'])
                        if seq is None:seq = previous.get(key)
                        if seq is not None and len(seq) != e['length']:
                            raise ValueError('Previously retrieved full scaffold length conflicts with official mapping')
                        if seq is None:
                            seq = cached_sequence(db, versions, e)
                        if seq is None:
                            pending[key] = e
                        else:
                            sequences[key] = seq; state['cached_contigs'] += 1
                    batchrows.append(dict(**row, scaffold=e['scaffold'], length=e['length'],
                        fasta_record_id=key, mapping_source=url, scaffold_source=e['url']))
                state['mapped_proteins'] += 1
            if pending:
                report('uploading_verified_scaffolds')
                _, _, wanted, selections, _ = prepare_cart(web, None, list(pending.values()))
                for key,e in pending.items():
                    e['selection'] = selections[(e['taxon'],e['scaffold'])][1]
                report('exporting_full_scaffolds')
                values = export_existing(web, settings['scaffold_cart'], list(pending.values()))
                for (taxon, scaffold), seq in values.items():
                    sequences[taxon+'|'+scaffold] = seq
                state['downloaded_contigs'] += len(values)
            # Save each completed batch before making another mapping request.
            keys = sorted({r['fasta_record_id'] for r in batchrows})
            path = batchdir / ('%06d.fna' % start)
            with path.open('w') as f:
                for key in keys:
                    f.write('>'+key+'\n')
                    seq = sequences[key]
                    for offset in range(0,len(seq),80): f.write(seq[offset:offset+80]+'\n')
                f.flush(); os.fsync(f.fileno())
            verify_saved(path, [entries[k] for k in keys])
            for key in keys:
                e=entries[key];sequence_cache.put(e['taxon'],e['scaffold'],e['length'],sequences[key],'verified_IMG_source_or_scaffold_export')
            for row in batchrows:
                row['sequence_sha256'] = hashlib.sha256(sequences[row['fasta_record_id']].encode()).hexdigest()
                mappings.write(json.dumps(row)+'\n')
            mappings.flush(); os.fsync(mappings.fileno())
            state.update(recovered_proteins=start+len(inputs[start:start+cfg['batch_size']]), full_contigs=len(sequences))
            report('batch_verified')
        final = out / 'full_contigs.fna'
        with final.open('w') as f:
            for key, seq in sequences.items():
                f.write('>'+key+'\n')
                for offset in range(0,len(seq),80): f.write(seq[offset:offset+80]+'\n')
            f.flush(); os.fsync(f.fileno())
        verify_saved(final, list(entries.values()))
        write_json(out/'completion.json', dict(completed=now(), **state,
            fasta_sha256=hashlib.sha256(final.read_bytes()).hexdigest(),
            mapping_method='Verified shared IMG mapping cache or official detail-page Scaffold Source link',
            full_length_and_nucleotide_integrity_verified=True, translation_performed=False))
        report('complete')
    except Exception as error:
        state['failure'] = error.reason if isinstance(error, Unresolved) else type(error).__name__
        if isinstance(error, ValueError):
            state['failure_detail'] = str(error)
        # Error messages may contain request session details: retain only safe codes.
        state['failed_at'] = now(); report('stopped_on_problem')
        raise SystemExit(1) from None
    finally:
        if mapping_cache is not None:mapping_cache.close()
        if sequence_cache is not None:sequence_cache.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    run(json.loads(args.config.read_text()))
