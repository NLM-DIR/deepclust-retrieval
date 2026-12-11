#!/usr/bin/env python3
"""Map an explicit protein list into the permanent cache without cart mutations."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path

from scripts.deepclust.providers.img.img_parallel_mapping import ParallelMapper
from scripts.deepclust.providers.img.img_batch_mapping import BatchMapper, ParallelBatchMapper
from scripts.deepclust.common.nucleotide_common import Unresolved, now, write_json


def run(cfg, resume=False):
    out = Path(cfg['output'])
    out.mkdir(parents=True, exist_ok=True)
    with (out/'worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        raw = Path(cfg['input']).read_bytes()
        request = dict(config=cfg, input_sha256=hashlib.sha256(raw).hexdigest())
        with Path(cfg['input']).open() as f:
            reader = csv.DictReader(f, delimiter='\t')
            if not {'protein', 'native', 'taxon'} <= set(reader.fieldnames or []):
                raise ValueError('Input requires protein, native and taxon columns')
            rows = list(reader)
        if any(not r['protein'] or not r['native'] or not r['taxon'].isdigit() for r in rows):
            raise ValueError('Every input must have an exact protein/native ID and numeric taxon')
        if len({r['protein'] for r in rows}) != len(rows):
            raise ValueError('Input must contain unique proteins')
        if not cfg.get('mapping_cache') or cfg['mapping_workers'] < 1:
            raise ValueError('Explicit mapping cache and positive worker count are required')
        state = dict(started=now(), requested_proteins=len(rows), processed_proteins=0,
                     mapping_cache_hits=0, mapped_relationships=0)
        if (out/'request.json').exists():
            previous = json.loads((out/'request.json').read_text())
            def identity(receipt):
                value = dict(receipt, config=dict(receipt['config']))
                for key in ('mapping_method', 'mapping_batch_size', 'mapping_workers', 'unmapped_output'):
                    value['config'].pop(key, None)
                return value
            if not resume or identity(previous) != identity(request):
                raise ValueError('Resume requires identical configuration and input fingerprint')
            state = json.loads((out/'status.json').read_text())
            for key in ('failure', 'failure_detail'):
                state.pop(key, None)
            state['resumed'] = now()
            with (out/'resume_requests.jsonl').open('a') as f:
                f.write(json.dumps(dict(request, resumed=state['resumed']))+'\n')
        else:
            if resume:
                raise ValueError('No existing job to resume')
            write_json(out/'request.json', request)
        if not 0 <= state['processed_proteins'] <= len(rows):
            raise ValueError('Checkpoint exceeds input')
        state.setdefault('unmapped_proteins', 0)
        state.setdefault('mapped_proteins', state['processed_proteins']-state['unmapped_proteins'])
        unmapped_path = Path(cfg['unmapped_output'])
        unmapped_path.parent.mkdir(parents=True, exist_ok=True)
        unmapped = {}
        if unmapped_path.exists():
            with unmapped_path.open() as f:
                unmapped = {r['protein']: r for r in csv.DictReader(f, delimiter='\t')}
        def save_unmapped():
            temporary = unmapped_path.with_name(unmapped_path.name+'.partial')
            fields = list(reader.fieldnames)+['reason', 'detail', 'source', 'checked_at']
            with temporary.open('w') as f:
                writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
                writer.writeheader()
                writer.writerows(unmapped.values())
                f.flush()
                os.fsync(f.fileno())
            temporary.replace(unmapped_path)
        state['unmapped_output'] = str(unmapped_path)
        def report(stage):
            state.update(stage=stage, updated=now(), mapping_workers=cfg['mapping_workers'])
            write_json(out/'status.json', state)
            print(json.dumps(state), flush=True)
        local_results = {}
        if cfg.get('local_metadata_export'):
            from scripts.deepclust.providers.img.img_local_metadata import cache_export_mappings
            from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
            remaining=rows[state['processed_proteins']:]
            resolved={r['protein']:dict(r,reason='') for r in remaining}
            local_cache=MappingCache(cfg['mapping_cache'],cfg['mapping_cache_timeout_seconds'])
            try:
                report('local_export_mapping')
                local=cache_export_mappings(resolved,resolved,local_cache,cfg['local_metadata_export'])
                for protein in local['stored_proteins']:
                    row=resolved[protein]
                    links=[dict(scaffold=r['scaffold_id'],length=r['scaffold_length'],
                                url=cfg['local_metadata_export']['protein_directory'])
                           for r in local['matches'][protein]]
                    local_results[protein]=dict(row=row,links=links,
                        source=cfg['local_metadata_export']['protein_directory'],
                        mapping_cache_hit=False,mapping_method='local_metadata_export')
                state['local_export_mapped']=len(local_results)
                state['local_export_ambiguous']=local['ambiguous']
                report('local_export_mapping_finished')
            except Exception as error:
                state['failure']=error.reason if isinstance(error,Unresolved) else type(error).__name__
                if isinstance(error,Unresolved):state['failure_detail']=error.detail
                report('stopped_on_problem')
                raise
            finally:
                local_cache.close()
        settings = json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        method = cfg.get('mapping_method', 'individual_detail')
        if method == 'expanded_table':
            if cfg['mapping_batch_size'] < 1:
                raise ValueError('Batch mapping requires positive batch size')
            size = cfg['mapping_batch_size']*cfg['mapping_workers']
        elif method == 'individual_detail':
            size = cfg['mapping_workers']
        else:
            raise ValueError('Unrecognized mapping_method')
        mapper = None
        state.update(mapping_method=method, proteins_per_window=size)
        if method == 'expanded_table':
            state['proteins_per_batch'] = cfg['mapping_batch_size']
        try:
            with (out/'mapping_observations.jsonl').open('a') as evidence:
                while state['processed_proteins'] < len(rows):
                    start = state['processed_proteins']
                    window = rows[start:start+size]
                    state['current_window_first_protein'] = window[0]['protein']
                    report('mapping')
                    local_window = [local_results[r['protein']] for r in window if r['protein'] in local_results]
                    remote_window = [r for r in window if r['protein'] not in local_results]
                    if remote_window and mapper is None:
                        if method == 'expanded_table':
                            mapper = (BatchMapper(cfg, settings) if cfg['mapping_workers'] == 1
                                      else ParallelBatchMapper(cfg, settings))
                        else:
                            mapper = ParallelMapper(cfg, settings, cfg['mapping_workers'])
                    results = local_window + (mapper.map_rows(remote_window) if remote_window else [])
                    for result in results:
                        evidence.write(json.dumps(result)+'\n')
                        row = result['row']
                        if result.get('status') == 'unmapped':
                            unmapped[row['protein']] = dict(row, reason=result['reason'],
                                detail=result.get('detail', ''), source=result.get('source', ''), checked_at=now())
                        else:
                            unmapped.pop(row['protein'], None)
                    evidence.flush()
                    os.fsync(evidence.fileno())
                    save_unmapped()
                    # Every relationship is already durable in the shared mapping cache.
                    # Replay an interrupted window through that cache; never skip inputs.
                    state['processed_proteins'] += len(window)
                    skipped = sum(r.get('status') == 'unmapped' for r in results)
                    state['unmapped_proteins'] += skipped
                    state['mapped_proteins'] += len(window)-skipped
                    state['mapping_cache_hits'] += sum(bool(r.get('mapping_cache_hit')) for r in results)
                    state['mapped_relationships'] += sum(len(r['links']) for r in results)
                    report('mapped')
            report('complete')
            write_json(out/'completion.json', dict(state, input_sha256=request['input_sha256']))
        except Exception as error:
            state['failure'] = error.reason if isinstance(error, Unresolved) else type(error).__name__
            if isinstance(error, Unresolved):
                state['failure_detail'] = error.detail
            report('stopped_on_problem')
            raise
        finally:
            if mapper is not None:mapper.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    run(json.loads(args.config.read_text()), args.resume)
