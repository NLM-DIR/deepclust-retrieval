#!/usr/bin/env python3
"""Cache the original OM-RGC v1 identifier crosswalk for Metaclust retrieval."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import fcntl
import gzip
import json
from pathlib import Path
import sqlite3
import time

from scripts.deepclust.providers.agnostos.agnostos_source_contigs import fetch
from scripts.deepclust.common.nucleotide_common import now, write_json

URL = source_setting(__file__, 'URL')
MD5 = source_setting(__file__, 'MD5')
SIZE = source_setting(__file__, 'SIZE')



def prepare(root):
    archive = fetch(root, URL, MD5, SIZE)
    final = root/'omrgc_v1.sqlite'
    if final.exists():
        with sqlite3.connect(final.as_uri()+'?mode=ro', uri=True) as db:
            receipt = json.loads(db.execute('SELECT payload FROM receipt').fetchone()[0])
        if receipt['md5'] != MD5:
            raise ValueError('Existing OM-RGC index belongs to a different source')
        return
    partial = Path(str(final)+'.partial')
    partial.unlink(missing_ok=True)
    db = sqlite3.connect(partial)
    db.execute('PRAGMA journal_mode=OFF')
    db.execute('PRAGMA synchronous=OFF')
    db.execute('PRAGMA cache_size=-262144')
    db.execute('CREATE TABLE genes(catalogue_id TEXT PRIMARY KEY,source_gene_id TEXT) WITHOUT ROWID')
    db.execute('CREATE TABLE receipt(payload TEXT)')
    batch = []
    count = 0
    last = 0
    with gzip.open(archive, 'rt') as handle:
        header = handle.readline().rstrip('\n').split('\t')
        if header[:2] != ['OM-RGC_ID', 'GeneID']:
            raise ValueError('Unexpected OM-RGC source schema')
        for line in handle:
            fields = line.split('\t', 2)
            if len(fields) != 3:
                raise ValueError('Malformed OM-RGC row')
            batch.append(tuple(fields[:2]))
            if len(batch) >= 50000:
                db.executemany('INSERT INTO genes VALUES (?,?)', batch)
                count += len(batch)
                batch = []
                if time.monotonic()-last >= 60:
                    write_json(root/'omrgc_status.json', dict(updated=now(),stage='indexing',genes=count))
                    print(now(), 'OMRGC genes indexed', count, flush=True)
                    last = time.monotonic()
    if batch:
        db.executemany('INSERT INTO genes VALUES (?,?)', batch)
        count += len(batch)
    if count != source_setting(__file__,'GENE_RECORDS'):
        raise ValueError('OM-RGC complete catalogue row count differs')
    receipt = dict(updated=now(),source_url=URL,md5=MD5,bytes=SIZE,genes=count)
    db.execute('INSERT INTO receipt VALUES (?)', (json.dumps(receipt),))
    db.commit()
    db.close()
    partial.replace(final)
    write_json(root/'omrgc_status.json', dict(stage='ready',**receipt))


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with (args.cache/'omrgc.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        prepare(args.cache)


if __name__ == '__main__':
    main()
