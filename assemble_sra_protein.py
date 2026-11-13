#!/usr/bin/env python3
"""Protein-guided candidate nucleotide assembly using NCBI SAUTE_PROT."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess
import time


def fingerprint(path):
    path = Path(path).resolve(strict=True)
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return {'path': str(path), 'bytes': path.stat().st_size, 'sha256': digest.hexdigest()}


def fasta_stats(path, alphabet, allow_empty=False):
    ids, lengths, current = [], [], None
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current == 0 or not line[1:].strip():
                    raise ValueError(f'Empty FASTA record in {path}')
                if current is not None:
                    lengths.append(current)
                ids.append(line[1:].split()[0])
                current = 0
            else:
                if current is None or set(line.upper()) - set(alphabet):
                    raise ValueError(f'Invalid FASTA sequence in {path}')
                current += len(line)
    if current == 0:
        raise ValueError(f'Empty FASTA record in {path}')
    if current is not None:
        lengths.append(current)
    if not ids and not allow_empty:
        raise ValueError(f'No FASTA records in {path}')
    if len(ids) != len(set(ids)):
        raise ValueError(f'Duplicate FASTA identifiers in {path}')
    return {'records': len(ids), 'total_residues': sum(lengths),
            'minimum_length': min(lengths) if lengths else None,
            'maximum_length': max(lengths) if lengths else None}


def prepare(args):
    if not re.fullmatch(r'(SRR|ERR|DRR)[0-9]+', args.sra_accession):
        raise ValueError('Supply one SRA run accession (SRR/ERR/DRR), not a sample accession')
    config_path = Path(args.config).resolve(strict=True)
    cfg = json.loads(config_path.read_text())
    binary = Path(cfg['saute_prot']).resolve(strict=True)
    target = Path(args.protein_fasta).resolve(strict=True)
    stats = fasta_stats(target, 'ABCDEFGHIJKLMNOPQRSTUVWXYZ*')
    for field in ('cores', 'estimated_kmers', 'max_variants'):
        if type(cfg[field]) is not int or cfg[field] <= 0:
            raise ValueError(f'{field} must be an explicit positive integer')
    if type(cfg['extend_ends']) is not bool:
        raise ValueError('extend_ends must be explicitly true or false')
    extra = cfg['additional_args']
    if not isinstance(extra, list) or not all(isinstance(v, str) for v in extra):
        raise ValueError('additional_args must be a list of strings')
    reserved = {'targets', 'sra_run', 'reads', 'gfa', 'all_variants', 'selected_variants',
                'cores', 'estimated_kmers', 'max_variants', 'extend_ends', 'genetic_code',
                'na_targets', 'help', 'version', 'use_paired_ends'}
    help_result = subprocess.run([str(binary), '--help'], capture_output=True, text=True, check=True)
    help_text = help_result.stdout + help_result.stderr
    options = set(re.findall(r'--([a-z_]+)', help_text))
    for item in extra:
        if item.startswith('-'):
            name = item.lstrip('-').split('=')[0]
            if name in reserved or name not in options or not item.startswith('--'):
                raise ValueError(f'Forbidden or unsupported additional option: {item}')
    codes = {int(v) for v in re.findall(r'^\s+(\d+)\s+.+Code', help_text, re.M)}
    if args.genetic_code not in codes:
        raise ValueError('Genetic code is not listed by the installed SAUTE_PROT')
    out = Path(args.output).resolve()
    command = [str(binary), '--targets', str(out / 'targets.faa'),
               '--genetic_code', str(args.genetic_code), '--cores', str(cfg['cores']),
               '--estimated_kmers', str(cfg['estimated_kmers']),
               '--max_variants', str(cfg['max_variants']),
               '--gfa', str(out / 'assembly.gfa'),
               '--all_variants', str(out / 'all_variants.fna'),
               '--selected_variants', str(out / 'selected_variants.fna')]
    read_files = []
    if args.reads:
        for group in args.reads:
            paths = [Path(p).resolve(strict=True) for p in group.split(',')]
            if len(paths) not in (1, 2):
                raise ValueError('Each --reads value must be one file or two comma-separated mates')
            read_files.extend(fingerprint(p) for p in paths)
            command += ['--reads', ','.join(map(str, paths))]
        if args.interleaved:
            if any(',' in group for group in args.reads):
                raise ValueError('Do not combine --interleaved with comma-separated mates')
            command.append('--use_paired_ends')
    else:
        if args.interleaved:
            raise ValueError('--interleaved requires --reads')
        if 'sra_run' not in options:
            raise ValueError('This SAUTE_PROT build lacks SRA support; supply local --reads')
        command += ['--sra_run', args.sra_accession]
    if cfg['extend_ends']:
        command.append('--extend_ends')
    command += extra
    version = subprocess.run([str(binary), '--version'], capture_output=True, text=True, check=True)
    return {'sra_accession': args.sra_accession, 'genetic_code': args.genetic_code,
            'protein_fasta': fingerprint(target), 'targets': stats,
            'config_file': fingerprint(config_path), 'configuration': cfg,
            'software': fingerprint(binary), 'version': (version.stdout + version.stderr).strip(),
            'wrapper': fingerprint(__file__), 'command': command, 'output': str(out),
            'read_source': 'supplied_files' if args.reads else 'SRA_via_NGS',
            'read_files': read_files,
            'read_provenance_limit': ('File/run association is supplied by caller' if args.reads else
                                      'SRA accession recorded; streamed read content is not independently hashed'),
            'interpretation': 'New target-guided assembly candidates; not official original-parent mappings'}


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


def run(request):
    out = Path(request['output'])
    out.mkdir(parents=True, exist_ok=False)
    request['started_at'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    write_json(out / 'request.json', request)
    (out / 'targets.faa').write_bytes(Path(request['protein_fasta']['path']).read_bytes())
    if fingerprint(out / 'targets.faa')['sha256'] != request['protein_fasta']['sha256']:
        raise ValueError('Target input changed during preparation')
    started = time.monotonic()
    summary = {'status': 'running', 'sra_accession': request['sra_accession']}
    write_json(out / 'summary.json', summary)
    try:
        with (out / 'saute.log').open('w') as log:
            process = subprocess.run(request['command'], stdout=log, stderr=subprocess.STDOUT)
        summary['returncode'] = process.returncode
        if process.returncode:
            raise RuntimeError(f'SAUTE_PROT exited {process.returncode}; see {out / "saute.log"}')
        outputs = {}
        for name in ('assembly.gfa', 'all_variants.fna', 'selected_variants.fna'):
            outputs[name] = fingerprint(out / name)
            if name.endswith('.fna'):
                outputs[name]['fasta'] = fasta_stats(out / name, 'ACGTRYSWKMBDHVN', allow_empty=True)
        summary['outputs'] = outputs
        count = outputs['selected_variants.fna']['fasta']['records']
        summary['status'] = 'assembled_candidates' if count else 'no_assembly'
        summary['validation'] = 'FASTA syntax/alphabet/length and checksums; no translation validation'
    except BaseException as error:
        summary.update(status='failed', error=f'{type(error).__name__}: {error}')
        raise
    finally:
        summary['elapsed_seconds'] = time.monotonic() - started
        summary['finished_at'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        write_json(out / 'summary.json', summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protein-fasta', required=True)
    parser.add_argument('--sra-accession', required=True)
    parser.add_argument('--genetic-code', type=int, required=True)
    parser.add_argument('--config', required=True)
    parser.add_argument('--output', required=True, help='New output directory; existing outputs are never overwritten')
    parser.add_argument('--reads', action='append', help='Optional existing raw FASTA/FASTQ(.gz), or mate1,mate2; otherwise read SRA directly')
    parser.add_argument('--interleaved', action='store_true')
    parser.add_argument('--plan', action='store_true', help='Check inputs and print command/provenance without accessing SRA or creating output files')
    args = parser.parse_args()
    request = prepare(args)
    print(shlex.join(request['command']), flush=True)
    print(json.dumps(request if args.plan else run(request), indent=2))


if __name__ == '__main__':
    main()
