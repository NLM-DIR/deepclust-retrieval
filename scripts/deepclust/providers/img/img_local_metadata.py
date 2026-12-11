"""Resolve requested IMG protein identities against an explicit local export.

This reads metadata only.  It does not fetch or synthesize scaffold sequences.
"""
from collections import defaultdict
from pathlib import Path

from scripts.deepclust.common.nucleotide_common import jgi_native

FIELDS = ['protein_id', 'taxon_id', 'scaffold_id', 'scaffold_length',
          'start_coord', 'end_coord', 'strand']


def cache_export_mappings(proteins, resolved, cache, config):
    """Scan once for exact native IDs and persist unambiguous full-length links.

    Missing records, taxa that cannot be disambiguated, conflicting lengths and
    missing lengths are not stored as complete mappings.  The caller may use
    its existing remote metadata and sequence retrieval paths for those cases.
    """
    import pyarrow.dataset as ds
    import pyarrow.parquet as pq

    directory = Path(config['protein_directory']).resolve(strict=True)
    if not directory.is_dir():
        raise ValueError('IMG export protein_directory is not a directory')
    samples = Path(config['samples_parquet']).resolve(strict=True)
    sample_table = pq.read_table(samples, columns=['taxon_id', 'analysis_type'])
    sample_types = dict(zip(sample_table['taxon_id'].to_pylist(),
                            sample_table['analysis_type'].to_pylist()))
    release = config['release']
    if not isinstance(release, str) or not release:
        raise ValueError('IMG export release must be specified')
    batch_rows = config['batch_rows']
    if type(batch_rows) is not int or batch_rows < 1:
        raise ValueError('IMG export batch_rows must be a positive integer')
    use_threads = config['use_threads']
    if type(use_threads) is not bool:
        raise ValueError('IMG export use_threads must be a boolean')
    by_native = defaultdict(list)
    for protein in proteins:
        native = resolved[protein].get('native') or jgi_native(protein)
        by_native[native].append(protein)
    if not by_native:
        return {'matches': {}, 'stored': 0, 'stored_proteins': [], 'ambiguous': 0}
    dataset = ds.dataset(str(directory), format='parquet')
    missing = set(FIELDS) - set(dataset.schema.names)
    if missing:
        raise ValueError('IMG export missing columns: ' + ', '.join(sorted(missing)))
    scanner = dataset.scanner(columns=FIELDS,
        filter=ds.field('protein_id').isin(list(by_native)),
        batch_size=batch_rows, use_threads=use_threads)
    observations = defaultdict(dict)
    for batch in scanner.to_batches():
        for row in batch.to_pylist():
            native = row['protein_id']
            if native not in by_native or row['taxon_id'] is None or not row['scaffold_id']:
                continue
            key = tuple(row[k] for k in FIELDS)
            row['analysis_type'] = sample_types.get(row['taxon_id'])
            observations[native][key] = row
    matches = {}; stored_proteins = []; ambiguous = 0
    with cache.db:
        for native, requested in by_native.items():
            observed = list(observations.get(native, {}).values())
            for protein in requested:
                context = resolved[protein]
                if context.get('reason') == 'taxon_ambiguous':
                    ambiguous += bool(observed)
                    continue
                taxon = str(context.get('taxon') or '')
                rows = [r for r in observed if not taxon or str(r['taxon_id']) == taxon]
                taxa = {str(r['taxon_id']) for r in rows}
                if len(taxa) > 1:
                    ambiguous += 1
                    continue
                if not rows:
                    continue
                matches[protein] = rows
                lengths = defaultdict(set)
                for row in rows:
                    lengths[row['scaffold_id']].add(row['scaffold_length'])
                if any(len(v) != 1 or next(iter(v)) is None or next(iter(v)) <= 0 for v in lengths.values()):
                    continue
                for row in rows:
                    evidence = dict(method='IMG_local_protein_metadata_export',
                        source_directory=str(directory), release=release,
                        original_input_protein=protein, **row)
                    cache._record('IMG', protein, native, str(row['taxon_id']),
                        row['scaffold_id'], row['scaffold_length'], 'original_scaffold',
                        release, 'verified', evidence)
                stored_proteins.append(protein)
    return {'matches': matches, 'stored': len(stored_proteins),
            'stored_proteins': stored_proteins, 'ambiguous': ambiguous}
