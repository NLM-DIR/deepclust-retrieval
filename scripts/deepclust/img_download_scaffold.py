#!/usr/bin/env python3
"""Download complete IMG scaffolds using the normal authenticated cart."""

import argparse
import json
import os
from pathlib import Path
import tempfile

from img_scaffold_cart import export_cart
from img_scaffold_web import ImgWeb


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True,
                        help='JSON with cookie_file, base_url, sources_file and defaults_file')
    parser.add_argument('taxon', help='Official numeric IMG taxon ID')
    parser.add_argument('scaffold', help='Exact scaffold ID, or @FILE with one ID per line')
    parser.add_argument('output', type=Path, help='New output FASTA path')
    args = parser.parse_args()
    if not args.taxon.isdigit():
        parser.error('Expected a numeric taxon and a scaffold ID without whitespace')
    if args.scaffold.startswith('@'):
        scaffolds = list(dict.fromkeys(Path(args.scaffold[1:]).read_text().splitlines()))
    else:
        scaffolds = [args.scaffold]
    if not scaffolds or any(not s or any(c.isspace() for c in s) for s in scaffolds):
        parser.error('Supply one exact nonempty scaffold ID per line')
    if args.output.exists():
        parser.error('Output already exists; choose a new path')
    config = json.loads(args.config.read_text())
    settings = json.loads(Path(config['sources_file']).read_text())['img_scaffold_retrieval.py']['queries']
    runtime = json.loads(Path(config['defaults_file']).read_text())['img_scaffold_retrieval.py']
    batch_size = config.get('batch_size', runtime['batch_size'])
    if not isinstance(batch_size, int) or batch_size < 1:
        parser.error('Configured batch_size must be a positive integer')
    batch_size = min(batch_size, settings['scaffold_cart']['max_export_scaffolds'])
    web = ImgWeb(config['base_url'], config['cookie_file'], runtime['timeout'],
                 runtime['max_hops'], settings, runtime['request_interval'])
    try:
        records = []
        for start in range(0, len(scaffolds), batch_size):
            batch = scaffolds[start:start + batch_size]
            records.extend(export_cart(web, args.taxon,
                                      [{'scaffold': s, 'url': config['base_url']} for s in batch],
                                      cleanup=True))
            print(f'Validated {len(records)}/{len(scaffolds)} full scaffolds', flush=True)
    finally:
        web.session.close()
    fd, name = tempfile.mkstemp(prefix='.img_scaffold_', dir=args.output.parent)
    temporary = Path(name)
    try:
        with os.fdopen(fd, 'w') as handle:
            for record in records:
                handle.write('>' + record['scaffold'] + '\n')
                sequence = record['sequence']
                for offset in range(0, len(sequence), 80):
                    handle.write(sequence[offset:offset + 80] + '\n')
            handle.flush()
            os.fsync(handle.fileno())
        # Publish without overwriting a file created while the request ran.
        os.link(temporary, args.output)
    finally:
        temporary.unlink(missing_ok=True)
    print(f'Saved {len(records)} full scaffolds, '
          f'{sum(r["length"] for r in records):,} nt → {args.output}')


if __name__ == '__main__':
    main()
