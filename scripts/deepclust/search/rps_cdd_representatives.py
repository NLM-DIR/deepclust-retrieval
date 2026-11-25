#!/usr/bin/env python3
"""Fetch selected CDD profiles and search DeepClust representative shards."""
import argparse
import collections
import gzip
import hashlib
import math
import os
import subprocess
import json
import re
import shutil
import sys
import tarfile
import time
from pathlib import Path
import requests


def fetch_models(cfg):
    destination = Path(cfg['model_dir'])
    destination.mkdir(parents=True, exist_ok=True)
    wanted = {str(x['pssm_id']): x['accession'] for x in cfg['models']}
    found = set()
    if len(wanted) != len(cfg['models']):
        raise ValueError('duplicate PSSM IDs in configuration')
    for accession in wanted.values():
        if (destination/(accession+'.smp')).exists():
            raise FileExistsError(f'model output already exists: {accession}.smp')
    print('Streaming CDD archive:', cfg['cdd_archive_url'], flush=True)
    start = time.monotonic()
    with requests.get(cfg['cdd_archive_url'], stream=True, timeout=(30, 120)) as response:
        response.raise_for_status()
        print('Archive HTTP status:', response.status_code, '; compressed bytes:', response.headers.get('Content-Length', 'unknown'), flush=True)
        response.raw.decode_content = False
        with tarfile.open(fileobj=response.raw, mode='r|gz') as archive:
            for index, member in enumerate(archive, 1):
                if not member.isfile() or not member.name.endswith('.smp'):
                    continue
                source = archive.extractfile(member)
                if source is None:
                    continue
                head = source.read(2048)
                match = re.search(rb'tag\s+id\s+(\d+)', head)
                if match and match.group(1).decode() in wanted:
                    model_id = match.group(1).decode()
                    accession = wanted[model_id]
                    path = destination/(accession+'.smp')
                    with path.open('xb') as output:
                        output.write(head)
                        shutil.copyfileobj(source, output, length=1024*1024)
                    found.add(model_id)
                    print('Saved:', accession, 'PSSM', model_id, 'archive member', member.name, 'bytes', path.stat().st_size, flush=True)
                    if found == set(wanted):
                        break
                if index % 10000 == 0:
                    print('Archive entries examined:', index, 'elapsed seconds:', round(time.monotonic()-start), flush=True)
    missing = set(wanted)-found
    if missing:
        raise RuntimeError('PSSM IDs not found in archive: '+', '.join(sorted(missing)))
    print('Downloaded both requested profiles.', flush=True)


FIELDS = 'qseqid sseqid evalue bitscore pident length mismatch gapopen qstart qend sstart send qlen slen qcovhsp'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def volume_path(cfg, index):
    return f"{cfg['representative_db']}.{index:02d}"


def volume_info(cfg, index):
    output = subprocess.check_output([cfg['blastdbcmd'], '-db', volume_path(cfg, index), '-info'], text=True)
    match = re.search(r'([\d,]+) sequences;\s*([\d,]+) total residues', output)
    if not match:
        raise ValueError(f'could not parse volume {index} metadata')
    return int(match.group(1).replace(',', '')), int(match.group(2).replace(',', ''))


def prepare(cfg):
    root = Path(cfg['output_dir'])
    path = root/'manifest.json'
    if path.exists():
        raise FileExistsError(f'manifest exists: {path}')
    vols = []
    for i in range(cfg['volume_count']):
        prefix = Path(volume_path(cfg, i))
        files = {}
        for ext in ('.pin', '.phr', '.psq'):
            f = Path(str(prefix)+ext)
            st = f.stat()
            files[ext] = {'size': st.st_size, 'mtime_ns': st.st_mtime_ns}
        count, residues = volume_info(cfg, i)
        vols.append({'index': i, 'files': files, 'sequences': count, 'residues': residues})
    models = {}
    for f in sorted(Path(cfg['model_dir']).glob('xpb_xpf.*')):
        if f.is_file():
            models[f.name] = digest(f)
    if not any(x.endswith('.rps') for x in models):
        raise ValueError('RPS profile database not found')
    model_inputs = {x['accession']: digest(Path(cfg['model_dir'])/(x['accession']+'.smp')) for x in cfg['models']}
    info = subprocess.check_output([cfg['blastdbcmd'], '-db', cfg['profile_db'], '-info'], text=True)
    print('Profile database:', info.splitlines()[1].strip(), flush=True)
    if not re.search(r'\b2 sequences;', info):
        raise ValueError('expected exactly two profile models')
    for name in ('logs', 'shards', 'work', 'pilot'):
        (root/name).mkdir(parents=True, exist_ok=True)
    manifest = {'config': cfg, 'volumes': vols, 'profile_db_sha256': models,
                'model_sha256': model_inputs, 'rpsblast_version': subprocess.check_output([cfg['rpsblast'], '-version'], text=True).strip(),
                'total_sequences': sum(v['sequences'] for v in vols), 'total_residues': sum(v['residues'] for v in vols)}
    path.write_text(json.dumps(manifest, indent=2)+'\n')
    print('Prepared', len(vols), 'volumes;', manifest['total_sequences'], 'proteins;', manifest['total_residues'], 'residues.', flush=True)


def verify_snapshot(cfg, manifest, index):
    volume = manifest['volumes'][index]
    for ext, expected in volume['files'].items():
        st = Path(volume_path(cfg, index)+ext).stat()
        if st.st_size != expected['size'] or st.st_mtime_ns != expected['mtime_ns']:
            raise ValueError(f'representative volume changed: {index}{ext}')
    for name, expected in manifest['profile_db_sha256'].items():
        if digest(Path(cfg['model_dir'])/name) != expected:
            raise ValueError(f'profile database changed: {name}')


def run_shard(cfg, index, pilot=False):
    root = Path(cfg['output_dir'])
    manifest = json.loads((root/'manifest.json').read_text())
    if manifest['config'] != cfg:
        raise ValueError('configuration differs from frozen manifest')
    if index < 0 or index >= len(manifest['volumes']):
        raise ValueError(f'invalid shard: {index}')
    verify_snapshot(cfg, manifest, index)
    dest = root/('pilot' if pilot else 'shards')
    prefix = 'pilot_00' if pilot else f'shard_{index:02d}'
    out = dest/(prefix+'.tsv.gz')
    partial = dest/(prefix+'.partial.tsv.gz')
    receipt = dest/(prefix+'.json')
    if out.exists() or partial.exists() or receipt.exists():
        raise FileExistsError(f'output already exists for {prefix}; inspect it before retrying')
    source_err = dest/(prefix+'.blastdbcmd.log')
    rps_err = dest/(prefix+'.rpsblast.log')
    gzip_err = dest/(prefix+'.gzip.log')
    started = time.monotonic()
    env = dict(os.environ, TMPDIR=str(root/'work'))
    commands = {
        'source': [cfg['blastdbcmd'], '-db', volume_path(cfg, index), '-entry', 'all', '-outfmt', '%f'],
        'rpsblast': [cfg['rpsblast'], '-query', '-', '-db', cfg['profile_db'], '-evalue', str(cfg['evalue']),
                     '-seg', cfg['seg'], '-comp_based_stats', cfg['composition_stats'], '-max_target_seqs', '2',
                     '-num_threads', str(cfg['threads_per_task']), '-outfmt', '6 '+FIELDS],
        'gzip': [cfg['gzip'], '-n', '-'+str(cfg['gzip_level']), '-c'],
    }
    count = 0
    processes = []
    try:
        with source_err.open('wb') as serr, rps_err.open('wb') as rerr, gzip_err.open('wb') as gerr, partial.open('xb') as output:
            source = subprocess.Popen(commands['source'], stdout=subprocess.PIPE, stderr=serr, env=env)
            rps = subprocess.Popen(commands['rpsblast'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=rerr, env=env)
            zipper = subprocess.Popen(commands['gzip'], stdin=rps.stdout, stdout=output, stderr=gerr, env=env)
            processes = [source, rps, zipper]
            rps.stdout.close()
            if pilot:
                for line in source.stdout:
                    if line.startswith(b'>'):
                        if count == cfg['pilot_sequences']:
                            break
                        count += 1
                    rps.stdin.write(line)
                source.terminate()
            else:
                first = True
                prev = b''
                while True:
                    block = source.stdout.read(1024*1024)
                    if not block:
                        break
                    count += block.count(b'\n>')
                    if first and block.startswith(b'>'):
                        count += 1
                    if prev == b'\n' and block.startswith(b'>'):
                        count += 1
                    prev = block[-1:]
                    first = False
                    rps.stdin.write(block)
            source.stdout.close()
            rps.stdin.close()
            source_code = source.wait()
            rps_code = rps.wait()
            gzip_code = zipper.wait()
    except BaseException:
        for process in processes:
            if process.poll() is None:
                process.terminate()
        for process in processes:
            process.wait()
        raise
    if (not pilot and source_code != 0) or rps_code != 0 or gzip_code != 0:
        raise RuntimeError(f'{prefix} failed: blastdbcmd={source_code}, rpsblast={rps_code}, gzip={gzip_code}; see logs and partial output')
    expected = cfg['pilot_sequences'] if pilot else manifest['volumes'][index]['sequences']
    if count != expected:
        raise ValueError(f'{prefix} expected {expected} input proteins but streamed {count}')
    verify_snapshot(cfg, manifest, index)
    partial.rename(out)
    result = {'index': index, 'pilot': pilot, 'input_proteins': count, 'expected_proteins': expected,
              'compressed_bytes': out.stat().st_size, 'elapsed_seconds': round(time.monotonic()-started, 3),
              'commands': commands, 'evalue': cfg['evalue'], 'outfmt_fields': FIELDS.split(),
              'profile_db_residues': 692}
    receipt.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2), flush=True)


def scheduler(cfg, action, hold=None):
    script = str(Path(__file__).resolve())
    config_path = cfg['_config_path']
    root = Path(cfg['output_dir'])
    args = [cfg['qsub'], '-terse', '-cwd', '-P', cfg['project'], '-q', cfg['queue'],
            '-N', 'xpbxpf_'+action, '-o', str(root/'logs'), '-e', str(root/'logs')]
    if action in ('worker', 'pilot'):
        args += ['-pe', 'multicore', str(cfg['worker_slots']), '-l', cfg['worker_resources']]
    else:
        args += ['-l', cfg['merge_resources']]
    if action == 'worker':
        args += ['-t', f"1-{cfg['volume_count']}", '-tc', str(cfg['concurrent_tasks'])]
    if hold:
        args += ['-hold_jid', str(hold)]
    args += ['-b', 'y', cfg['python'], script, action, '--config', config_path]
    result = subprocess.check_output(args, text=True).strip()
    match = re.match(r'(\d+)', result)
    if not match:
        raise RuntimeError('unrecognized qsub response: '+result)
    print('Submitted', action, 'job', result, flush=True)
    return match.group(1)


def submit(cfg):
    root = Path(cfg['output_dir'])
    path = root/'submission.json'
    if path.exists():
        raise FileExistsError(f'submission already recorded: {path}')
    manifest = json.loads((root/'manifest.json').read_text())
    actual = {k:v for k,v in cfg.items() if k != '_config_path'}
    if manifest['config'] != actual:
        raise ValueError('configuration differs from frozen manifest')
    pilot = json.loads((root/'pilot'/'pilot_00.json').read_text())
    print('Pilot complete:', pilot['input_proteins'], 'proteins;', pilot['compressed_bytes'], 'bytes.', flush=True)
    worker = scheduler(cfg, 'worker')
    submission = {'worker_job': worker, 'config_path': cfg['_config_path']}
    path.write_text(json.dumps(submission, indent=2)+'\n')
    merge = scheduler(cfg, 'merge', hold=worker)
    submission['merge_job'] = merge
    path.write_text(json.dumps(submission, indent=2)+'\n')
    print('All shard jobs and the dependent merge were submitted.', flush=True)


def merge(cfg):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root = Path(cfg['output_dir'])
    manifest = json.loads((root/'manifest.json').read_text())
    if manifest['config'] != cfg:
        raise ValueError('configuration differs from frozen manifest')
    out = root/'domain_hits.tsv.gz'
    part = root/'domain_hits.partial.tsv.gz'
    figpath = root/'evalue_histogram.png'
    summarypath = root/'summary.json'
    if any(x.exists() for x in (out, part, figpath, summarypath)):
        raise FileExistsError('merged output already exists; inspect before retrying')
    for i in range(cfg['volume_count']):
        stem = root/'shards'/f'shard_{i:02d}'
        data = json.loads(Path(str(stem)+'.json').read_text())
        if data['index'] != i or data['input_proteins'] != manifest['volumes'][i]['sequences']:
            raise ValueError(f'invalid completion receipt: shard {i}')
        if not Path(str(stem)+'.tsv.gz').is_file():
            raise FileNotFoundError(f'missing output: shard {i}')
    counts = {str(x['pssm_id']): collections.Counter() for x in cfg['models']}
    zeros = collections.Counter()
    rowcounts = collections.Counter()
    with gzip.open(part, 'wt', compresslevel=cfg['gzip_level']) as output:
        output.write('\t'.join(FIELDS.split()+['scovhsp'])+'\n')
        for i in range(cfg['volume_count']):
            source = root/'shards'/f'shard_{i:02d}.tsv.gz'
            with gzip.open(source, 'rt') as f:
                for line in f:
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) != len(FIELDS.split()):
                        raise ValueError(f'malformed output in shard {i}')
                    model = fields[1].split('|')[-1]
                    if model not in counts:
                        raise ValueError(f'unexpected model ID: {fields[1]}')
                    evalue = float(fields[2])
                    if not math.isfinite(evalue) or evalue < 0 or evalue > cfg['evalue']:
                        raise ValueError(f'invalid reported E-value: {fields[2]}')
                    if evalue == 0:
                        zeros[model] += 1
                    else:
                        counts[model][math.floor(-math.log10(evalue))] += 1
                    rowcounts[model] += 1
                    sstart, send, slen = int(fields[10]), int(fields[11]), int(fields[13])
                    if slen <= 0:
                        raise ValueError('invalid subject length')
                    scov = 100.0 * (abs(send-sstart)+1)/slen
                    output.write('\t'.join(fields+[f'{scov:.3f}'])+'\n')
            print('Merged shard', i, flush=True)
    part.rename(out)
    fig, axes = plt.subplots(2, 1, figsize=(13, 8), constrained_layout=True)
    for ax, model in zip(axes, cfg['models']):
        mid = str(model['pssm_id'])
        xs = sorted(counts[mid])
        ax.bar(xs, [counts[mid][x] for x in xs], width=.95, color='#246b9c')
        ax.set_title(f"{model['label']} ({model['accession']}): {rowcounts[mid]:,} domain alignments; E=0/underflow: {zeros[mid]:,}")
        ax.set_ylabel('Domain alignments')
        ax.set_xlabel('−log10(E-value); each bar spans one order of magnitude')
        ax.grid(axis='y', alpha=.25)
    fig.suptitle('RPS-BLAST E-value distribution, E ≤ 10; all domain alignments')
    fig.savefig(figpath, dpi=180)
    plt.close(fig)
    summary = {'total_input_proteins': manifest['total_sequences'], 'evalue_cutoff': cfg['evalue'],
               'evalue_database': 'two selected CDD profiles, 692 total model residues',
               'count_unit': 'domain alignments', 'models': {x['accession']: {'pssm_id': x['pssm_id'],
                   'domain_alignments': rowcounts[str(x['pssm_id'])], 'zero_evalues': zeros[str(x['pssm_id'])],
                   'histogram_bins': dict(sorted(counts[str(x['pssm_id'])].items()))} for x in cfg['models']},
               'columns': FIELDS.split()+['scovhsp'], 'output_sha256': digest(out), 'figure_sha256': digest(figpath)}
    summarypath.write_text(json.dumps(summary, indent=2)+'\n')
    print('Merged', sum(rowcounts.values()), 'domain alignments; histogram:', figpath, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['fetch-models', 'prepare', 'pilot', 'worker', 'merge', 'submit-pilot', 'submit'])
    parser.add_argument('--config', required=True, type=Path)
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    if args.action == 'fetch-models':
        fetch_models(cfg)
    elif args.action == 'prepare':
        prepare(cfg)
    elif args.action == 'pilot':
        run_shard(cfg, 0, pilot=True)
    elif args.action == 'worker':
        run_shard(cfg, int(os.environ['SGE_TASK_ID'])-1)
    elif args.action == 'merge':
        merge(cfg)
    else:
        cfg['_config_path'] = str(args.config.resolve())
        if args.action == 'submit-pilot':
            scheduler(cfg, 'pilot')
        else:
            submit(cfg)


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print('ERROR:', exc, file=sys.stderr, flush=True)
        sys.exit(1)
