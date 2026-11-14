#!/usr/bin/env python3
"""Download verified source assemblies, cache BLAST DBs, and run sample batches."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
from pathlib import Path
import subprocess
import time

from scripts.deepclust.search.assembly_tblastn import save, digest


def run(config):
    output = Path(config['output']); output.mkdir(parents=True, exist_ok=True)
    start = time.monotonic(); completed = {}; failed = {}
    def work(job):
        sample = job['sample_id']; settings = job['config']
        folder = Path(settings['output']); folder.mkdir(parents=True, exist_ok=True)
        request = folder / 'config.json'
        if request.exists() and json.loads(request.read_text()) != settings:
            raise ValueError('Existing sample configuration differs')
        save(request, settings)
        receipt = folder / 'complete.json'
        if receipt.exists():
            result = json.loads(receipt.read_text())
            if result['database_receipt_sha256'] != digest(Path(settings['database_cache']) / 'database.json'):
                raise ValueError('Completed search database differs')
            for record in result['outputs']:
                p = folder / record['name']
                if p.stat().st_size != record['bytes'] or digest(p) != record['sha256']:
                    raise ValueError('Completed sample result changed')
            return result
        source = Path(settings['source_bzip2']); source.parent.mkdir(parents=True, exist_ok=True)
        with (folder / 'worker.log').open('ab') as log:
            if not (Path(settings['database_cache']) / 'database.json').exists():
                subprocess.run([config['curl'], '--fail', '--location', '--silent', '--show-error',
                    '--connect-timeout', str(config['connect_timeout']), '--retry', str(config['download_retries']),
                    '--retry-delay', str(config['retry_delay']), '--retry-all-errors', '--continue-at', '-',
                    '--output', str(source), settings['source_url']], check=True, stdout=log, stderr=log)
            subprocess.run([config['python'], config['search_script'], '--config', str(request)], check=True, stdout=log, stderr=log)
        return json.loads(receipt.read_text())
    def publish():
        status = dict(completed_samples=len(completed), failed_samples=len(failed), total_samples=len(config['jobs']),
                      completed_proteins=sum(x['requested_proteins'] for x in completed.values()),
                      proteins_with_candidates=sum(x['proteins_with_candidates'] for x in completed.values()),
                      elapsed_seconds=time.monotonic() - start, failures=failed)
        save(output / 'status.json', status); print(json.dumps(status), flush=True)
        return status
    with ThreadPoolExecutor(max_workers=config['sample_workers']) as pool:
        futures = {pool.submit(work, job): job for job in config['jobs']}
        publish()
        for future in as_completed(futures):
            sample = futures[future]['sample_id']
            try:
                completed[sample] = future.result()
            except Exception as error:
                failed[sample] = repr(error)
            publish()
    # Keep sample scope in the merged rows and FASTA identifiers: source contig
    # identifiers can collide across independently assembled samples.
    with (output / 'alignments.tsv').open('w') as out, (output / 'full_matching_contigs.fna').open('w') as fasta:
        writer = None
        for job in config['jobs']:
            sample = job['sample_id']
            if sample not in completed:
                continue
            folder = Path(job['config']['output'])
            with (folder / 'alignments.tsv').open() as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                if writer is None:
                    writer = csv.DictWriter(out, fieldnames=['sample_id'] + reader.fieldnames, delimiter='\t'); writer.writeheader()
                for row in reader:
                    writer.writerow(dict(sample_id=sample, **row))
            path = folder / 'full_matching_contigs.fna'
            if path.exists():
                with path.open() as handle:
                    for line in handle:
                        fasta.write('>' + sample + '|' + line[1:] if line.startswith('>') else line)
    status = publish(); status.update(success=not failed, outputs=[dict(name=name, sha256=digest(output / name))
                                         for name in ['alignments.tsv', 'full_matching_contigs.fna']])
    save(output / 'complete.json', status)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    run(json.loads(parser.parse_args().config.read_text()))
