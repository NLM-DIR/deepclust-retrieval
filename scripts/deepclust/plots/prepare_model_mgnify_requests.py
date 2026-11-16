#!/usr/bin/env python3
"""Select the requested full-hit model batches in one pass; no database query."""
import argparse
import collections
import gzip
import hashlib
import json
from pathlib import Path
import re


def prepare(config):
    configs = [json.loads(Path(p).read_text()) for p in config['analyses']]
    assert len({c['model'] for c in configs}) == len(configs)
    assert len({(c['hits'], c['hits_summary']) for c in configs}) == 1
    source = Path(configs[0]['hits'])
    before = source.stat()
    summary = json.loads(Path(configs[0]['hits_summary']).read_text())
    assert summary['status'] == 'complete'
    models = {c['model'].encode(): c for c in configs}
    patterns = {m: re.compile(c['protein_pattern']) for m, c in models.items()}
    selected = {m: {} for m in models}
    counts = collections.Counter()
    accessions = collections.defaultdict(set)
    for c in configs:
        assert not Path(c['selected_proteins']).exists()
        assert not Path(c['selection_receipt']).exists()
    digest = hashlib.sha256()
    with source.open('rb') as handle:
        header = next(handle)
        digest.update(header)
        fields = header.rstrip(b'\n').split(b'\t')
        pi, mi, ai = [fields.index(x) for x in (b'target', b'model', b'model_accession')]
        for total, line in enumerate(handle, 1):
            digest.update(line)
            values = line.split(b'\t', max(pi, mi, ai) + 1)
            model = values[mi]
            if model in models:
                accession = values[pi].decode()
                match = patterns[model].fullmatch(accession)
                if match:
                    protein = int(match.group(1))
                    assert selected[model].get(protein, accession) == accession
                    selected[model][protein] = accession
                    counts[model] += 1
                    accessions[model].add(values[ai].decode())
            if total % config['progress_every_rows'] == 0:
                print(json.dumps({'rows': total, 'selected': {m.decode(): len(v) for m, v in selected.items()}}), flush=True)
    assert total == summary['outputs']['hits']['rows']
    assert digest.hexdigest() == summary['outputs']['hits']['sha256']
    assert (source.stat().st_size, source.stat().st_mtime_ns) == (before.st_size, before.st_mtime_ns)
    results = []
    for model, cfg in models.items():
        assert selected[model]
        output = Path(cfg['selected_proteins'])
        with gzip.open(output, 'wt', compresslevel=config['gzip_compresslevel']) as handle:
            handle.write('protein_accession\tprotein_id\n')
            for protein, accession in sorted(selected[model].items()):
                handle.write(f'{accession}\t{protein}\n')
        receipt = dict(status='complete', model=cfg['model'], hits=str(source),
                       input_bytes=before.st_size, input_mtime_ns=before.st_mtime_ns,
                       hits_sha256=digest.hexdigest(), total_hit_rows=total,
                       selected_hit_rows=counts[model], selected_proteins=len(selected[model]),
                       model_accessions=sorted(accessions[model]), selected_proteins_path=str(output),
                       selected_sha256=hashlib.sha256(output.read_bytes()).hexdigest())
        Path(cfg['selection_receipt']).write_text(json.dumps(receipt, indent=2) + '\n')
        results.append(receipt)
    print(json.dumps(results, indent=2), flush=True)
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    prepare(json.loads(parser.parse_args().config.read_text()))
