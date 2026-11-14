#!/usr/bin/env python3
"""Import names from saved official IMG table responses without HTTP or remapping."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import hashlib
import json
from pathlib import Path

from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.common.nucleotide_common import now, write_json


def import_names(cache, spec, columns):
    path = Path(spec['path'])
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != spec['sha256']:
        raise ValueError('Saved IMG table fingerprint changed')
    data = json.loads(raw)
    records = data[spec['records_key']] if spec['records_key'] is not None else data
    if not isinstance(records,list):
        raise ValueError('Expected an explicit table record list')
    annotations = []
    for row in records:
        taxon = str(row[columns['taxon']])
        identity = str(row[columns['protein']]).split()
        if len(identity)==3 and identity[:2]==[taxon,'assembled']:
            native=identity[2]
        elif len(identity)==1 and identity[0].isdigit():
            native=identity[0]
        else:
            raise ValueError('Table protein identity is not an exact IMG taxon/native pair')
        if not taxon.isdigit():
            raise ValueError('Invalid IMG taxon')
        annotation={field:row.get(columns[field]) for field in ['gene_name','gene_name_display']}
        for value in annotation.values():
            if value is not None and not isinstance(value,str):
                raise ValueError('Annotation must be text')
        annotations.append((taxon,native,annotation))
    stored=0
    for taxon,native,annotation in annotations:
        stored += cache.store_annotation(taxon,native,annotation,spec['source'],
            dict(kind='saved_official_expanded_table',path=str(path),sha256=digest,
                 observation_time_basis=spec['observation_time_basis']),spec['observed_at'])
    return dict(path=str(path),sha256=digest,rows_read=len(records),rows_with_names=stored)


def run(cfg):
    settings=json.loads(Path(cfg['source_settings']).read_text())
    columns=settings['img_scaffold_retrieval.py']['queries']['batch_mapping']['columns']
    cache=MappingCache(cfg['mapping_cache'],cfg['mapping_cache_timeout_seconds'])
    try:
        results=[import_names(cache,spec,columns) for spec in cfg['inputs']]
        counts=dict(cache.db.execute('SELECT "observations",count(*) FROM protein_annotations').fetchall())
        counts['distinct_taxon_native_pairs']=cache.db.execute(
            'SELECT count(*) FROM (SELECT DISTINCT taxon,native FROM protein_annotations)').fetchone()[0]
        report=dict(completed=now(),cache=str(cache.path),inputs=results,annotations=counts)
        write_json(cfg['report'],report)
        print(json.dumps(report,indent=2))
    finally:
        cache.close()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
