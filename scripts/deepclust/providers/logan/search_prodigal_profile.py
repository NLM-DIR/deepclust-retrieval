#!/usr/bin/env python3
"""Search LOGAN predictions or recruit Illumina pairs for profile-guided discovery and SAUTE."""
import argparse
from collections import Counter
from contextlib import closing
import csv
import fcntl
import io
import json
import os
from pathlib import Path
import re
import resource
import shutil
import subprocess
import time

from revalidate_current_contigs import fasta, read_fasta, streamed_fasta


FIELDS = (
    'run protein protein_aa contig contig_nt cds_start cds_end strand partial '
    'left_flank_nt right_flank_nt probability_pct aligned_columns profile_columns '
    'profile_coverage_pct protein_from protein_to profile_from profile_to '
    'hh_score single_profile_evalue'
).split()
OUTPUTS = ('passing.tsv', 'passing.faa', 'passing_contigs.fna')
STAT_LINE = re.compile(r'^Probab=([\d.]+)\s+E-value=(\S+)\s+Score=(\S+)\s+Aligned_cols=(\d+)', re.M)
CONSENSUS = re.compile(r'^([QT]) Consensus\s+(\d+)\s+\S+\s+(\d+)\s+\((\d+)\)', re.M)


def add_identity_flags(parser):
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--include-identical', dest='include_identical', action='store_true',
                       help='Keep qualifying exact query copies in the passing TSV and FASTAs')
    group.add_argument('--exclude-identical', dest='include_identical', action='store_false',
                       help='Count qualifying exact query copies but omit them from passing files')
    parser.set_defaults(include_identical=None)


def select_hit(counts, exact_query, include_identical):
    """Count a profile hit once and apply the same output policy to all files."""
    counts['pass_profile'] += 1
    counts['identical_pass' if exact_query else 'nonidentical_pass'] += 1
    if exact_query and not include_identical:
        counts['identical_seeds_excluded'] += 1
        return False
    counts['passing_proteins'] += 1
    return True


def gene_batches(records, minimum_aa, batch_nt, counts):
    batch, total = [], 0
    for header, seq in records:
        counts['contigs'] += 1
        # Even a partial CDS needs three bases per residue.
        if len(seq) < 3 * (minimum_aa + 1):
            continue
        if batch and total + len(seq) > batch_nt:
            yield batch
            batch, total = [], 0
        counts['contigs_to_prodigal'] += 1
        batch.append((header, seq))
        total += len(seq)
    if batch:
        yield batch


def checked_tool(cmd, data, **kwargs):
    result = subprocess.run(cmd, input=data, capture_output=True, text=True, **kwargs)
    if result.returncode:
        raise RuntimeError(f'{cmd[0]} exited {result.returncode}: {result.stderr[-1500:]}')
    return result.stdout


def score_protein(cfg, protein, seq):
    cmd = [
        cfg['hhsearch'],
        '-i',
        'stdin',
        '-d',
        cfg['database'],
        '-o',
        'stdout',
        '-M',
        'a2m',
        '-cpu',
        '1',
        '-p',
        '0',
        '-E',
        '1000000',
        '-v',
        '1',
        '-b',
        '1',
        '-B',
        '10',
        '-z',
        '1',
        '-Z',
        '10',
        '-maxmem',
        '1',
        '-maxres',
        str(max(len(seq), cfg['profile_columns']) + 64),
    ]
    out = checked_tool(cmd, f'>{protein}\n{seq}\n', env={**os.environ, 'HHLIB': cfg['hhlib']})
    for key, expected in [('Query', protein), ('Match_columns', str(len(seq))), ('Searched_HMMs', '1')]:
        match = re.search(r'^' + key + r'\s+(\S+)', out, re.M)
        if not match or match[1] != expected:
            raise ValueError(f'Unexpected HHsearch {key} in report for {protein}')
    sections = re.split(r'^No \d+\s*\n', out, flags=re.M)
    if len(sections) == 1:
        if re.search(r'^\s*\d+\s+\S+\s+[\d.]+\s+', sections[0], re.M):
            raise ValueError(f'HHsearch reported hits without alignments for {protein}')
        return None
    passing = []
    for section in sections[1:]:
        match = STAT_LINE.search(section)
        if not match or not section.startswith('>' + cfg['profile_name'] + '\n'):
            raise ValueError(f'Unexpected HHsearch hit detail in report for {protein}')
        prob, evalue, score, cols = match.groups()
        cols = int(cols)
        n = cfg['profile_columns']
        if float(prob) < cfg['minimum_probability'] or 100 * cols < cfg['minimum_coverage'] * n:
            continue
        endpoints = {'Q': [], 'T': []}
        for side, start, end, length in CONSENSUS.findall(section):
            if int(length) != (n if side == 'T' else len(seq)):
                raise ValueError(f'Incomplete profile or query in alignment for {protein}')
            endpoints[side].append((int(start), int(end)))
        q, t = endpoints['Q'], endpoints['T']
        if not q or not t or cols > min(t[-1][1] - t[0][0] + 1, q[-1][1] - q[0][0] + 1):
            raise ValueError(f'Invalid HHsearch coordinates for {protein}')
        passing.append(
            dict(
                probability_pct=prob,
                aligned_columns=cols,
                profile_columns=n,
                profile_coverage_pct=round(100 * cols / n, 2),
                protein_from=q[0][0],
                protein_to=q[-1][1],
                profile_from=t[0][0],
                profile_to=t[-1][1],
                hh_score=score,
                single_profile_evalue=evalue,
            )
        )
    return max(
        passing,
        key=lambda h: (float(h['probability_pct']), h['aligned_columns'], float(h['hh_score'])),
        default=None,
    )


def scan_batch(cfg, run, batch, seeds, counts, controls, writer, proteins, contigs):
    parents = {h.split()[0]: (h, s) for h, s in batch}
    if len(parents) != len(batch):
        raise ValueError(f'Duplicate contig identifier in {run}')
    data = ''.join(f'>{h}\n{s}\n' for h, s in batch)
    cmd = [cfg['prodigal'], '-i', '/dev/stdin', '-a', '/dev/stdout', '-o', '/dev/null', '-p', 'meta', '-q']
    predicted = checked_tool(cmd, data)
    kept = set()
    for header, seq in fasta(io.StringIO(predicted)):
        seq = seq.removesuffix('*')
        counts['predictions_on_eligible_contigs'] += 1
        if len(seq) <= cfg['protein_aa_gt']:
            continue
        protein, start, end, strand, attributes = header.split(' # ', 4)
        contig = protein.rsplit('_', 1)[0]
        _, dna = parents[contig]
        start, end, strand = int(start), int(end), int(strand)
        partial = dict(item.split('=', 1) for item in attributes.split(';') if '=' in item)['partial']
        counts['proteins_scored'] += 1
        hit = score_protein(cfg, protein, seq)
        if hit is None:
            continue
        exact_query = ','.join(seeds.get(seq, []))
        if exact_query:
            controls.append(
                dict(run=run, protein=protein, protein_aa=len(seq), identical_to=seeds[seq], **hit)
            )
        if not select_hit(counts, exact_query, cfg['include_identical']):
            continue
        writer.writerow(
            dict(
                run=run,
                protein=protein,
                protein_aa=len(seq),
                contig=contig,
                contig_nt=len(dna),
                cds_start=start,
                cds_end=end,
                strand=strand,
                partial=partial,
                left_flank_nt=start - 1,
                right_flank_nt=len(dna) - end,
                exact_query=exact_query,
                **hit,
            )
        )
        proteins.write(f'>{header}\n{seq}\n')
        kept.add(contig)
    for name in sorted(kept):
        header, seq = parents[name]
        contigs.write(f'>{header}\n{seq}\n')
    counts['passing_contigs'] += len(kept)


def search_run(cfg, run, seeds, base):
    dest = base / run
    work = base / (run + '.in_progress')
    if work.exists():
        # Keep failed attempts for diagnosis, publishing only a complete new attempt.
        work.rename(base / f'{run}.interrupted.{time.time_ns()}')
    work.mkdir()
    counts = Counter(
        dict.fromkeys(
            (
                'contigs',
                'contigs_to_prodigal',
                'predictions_on_eligible_contigs',
                'proteins_scored',
                'pass_profile',
                'identical_pass',
                'nonidentical_pass',
                'identical_seeds_excluded',
                'passing_proteins',
                'passing_contigs',
            ),
            0,
        )
    )
    controls = []
    start = time.monotonic()
    url = cfg['source_url'].format(run=run)
    print(time.strftime('%F %T'), run, 'started', flush=True)
    with (work / OUTPUTS[0]).open('x') as table, (work / OUTPUTS[1]).open('x') as proteins, (
        work / OUTPUTS[2]
    ).open('x') as contigs:
        writer = csv.DictWriter(table, fieldnames=FIELDS + ['exact_query'], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        with closing(streamed_fasta(url, cfg)) as records:
            for batch in gene_batches(records, cfg['protein_aa_gt'], cfg['batch_nt'], counts):
                scan_batch(cfg, run, batch, seeds, counts, controls, writer, proteins, contigs)
    if not counts['contigs']:
        raise ValueError(f'Source supplied zero contigs for {run}')
    check = cfg['positive_control']
    if run == check['run'] and not any(
        c['protein'] == check['protein'] and check['seed'] in c['identical_to'] for c in controls
    ):
        raise ValueError(f'Positive control failed for {run}')
    receipt = dict(
        run=run,
        source=url,
        **counts,
        include_identical=cfg['include_identical'],
        identical_matches=controls,
        excluded_controls=[] if cfg['include_identical'] else controls,
        elapsed_seconds=round(time.monotonic() - start, 1),
    )
    (work / 'summary.json').write_text(json.dumps(receipt, indent=2) + '\n')
    work.rename(dest)
    print(time.strftime('%F %T'), run, dict(counts), flush=True)
    return receipt


def publish(base, runs):
    complete = [base / run for run in runs if (base / run / 'summary.json').exists()]
    for name in OUTPUTS:
        pending = base / (name + '.partial')
        with pending.open('wb') as target:
            for i, folder in enumerate(complete):
                with (folder / name).open('rb') as source:
                    if name.endswith('.tsv') and i:
                        next(source)
                    shutil.copyfileobj(source, target)
        pending.replace(base / name)
    results = [json.loads((folder / 'summary.json').read_text()) for folder in complete]
    pending = base / 'summary.json.partial'
    pending.write_text(
        json.dumps(dict(completed_runs=len(results), total_runs=len(runs), runs=results), indent=2) + '\n'
    )
    pending.replace(base / 'summary.json')


def build_profile(args):
    """Reuse the HMMER MAP column to keep identical match states in HH-suite."""
    alignment = read_fasta(args.alignment)
    lengths = {len(seq) for seq in alignment.values()}
    if len(lengths) != 1:
        raise ValueError("Expected equal-length aligned FASTA records")
    model = args.hmmer_model.read_text()
    name = re.search(r"^NAME\s+(\S+)", model, re.M)[1]
    model_length = int(re.search(r"^LENG\s+(\d+)", model, re.M)[1])
    columns = []
    for line in model.splitlines():
        fields = line.split()
        if len(fields) == 26 and fields[0].isdigit():
            if int(fields[0]) != len(columns) + 1:
                raise ValueError("Unexpected HMMER match-state order")
            columns.append(int(fields[21]) - 1)
    if len(columns) != model_length or sorted(set(columns)) != columns:
        raise ValueError("Incomplete HMMER match-state to alignment-column map")
    if not columns or columns[0] < 0 or columns[-1] >= lengths.pop():
        raise ValueError("HMMER match column outside supplied alignment")
    match = set(columns)
    a3m = []
    for identifier, aligned in alignment.items():
        sequence = "".join(
            aa if i in match else aa.lower() for i, aa in enumerate(aligned) if i in match or aa != "-"
        )
        a3m.append(f">{identifier}\n{sequence}\n")
    profile_input = "".join(a3m)
    command = [
        str(args.hhmake),
        "-i",
        "stdin",
        "-o",
        "stdout",
        "-name",
        name,
        "-M",
        "a2m",
        "-id",
        "100",
        "-diff",
        "0",
        "-v",
        "1",
    ]
    model_text = checked_tool(command, profile_input, env={**os.environ, "HHLIB": str(args.hhlib)})
    if int(re.search(r"^LENG\s+(\d+)", model_text, re.M)[1]) != model_length:
        raise ValueError("HH-suite changed the number of match states")
    dest = args.output
    dest.mkdir()
    (dest / "seed.a3m").write_text(profile_input)
    entry = model_text.encode() + bytes(1)
    (dest / "seed_hhm.ffdata").write_bytes(entry)
    (dest / "seed_hhm.ffindex").write_text(f"{name}\t0\t{len(entry)}\n")
    record = dict(
        command=command,
        alignment=str(args.alignment.resolve()),
        hmmer_map=str(args.hmmer_model.resolve()),
        match_columns=[i + 1 for i in columns],
    )
    (dest / "build.json").write_text(json.dumps(record, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, help='Search configuration JSON')
    add_identity_flags(parser)
    actions = parser.add_subparsers(dest='action')
    rebuild = actions.add_parser('reassemble', help='Search all predictions once with PyHMMER and recruit read pairs')
    rebuild.add_argument('--config', dest='reassembly_config', type=Path, required=True)
    build = actions.add_parser('build-profile', help='Build the one-profile HHsearch database')
    for arg in ('alignment', 'hmmer-model', 'hhmake', 'hhlib', 'output'):
        build.add_argument('--' + arg, type=Path, required=True)
    args = parser.parse_args()
    if args.action == 'reassemble':
        if args.config or args.include_identical is not None:
            parser.error('use reassemble --config PATH without legacy filtering options')
        from reassemble_profile import run_reassembly
        run_reassembly(args.reassembly_config)
        return
    if args.action == 'build-profile':
        if args.config or args.include_identical is not None:
            parser.error('build-profile uses explicit profile inputs')
        build_profile(args)
        return
    if not args.config:
        parser.error('search requires --config')
    if args.include_identical is None:
        parser.error('search requires --include-identical or --exclude-identical')
    raw = args.config.read_bytes()
    cfg = json.loads(raw)
    if cfg.get('include_identical', args.include_identical) is not args.include_identical:
        parser.error('identity flag conflicts with include_identical in the configuration')
    cfg['include_identical'] = args.include_identical
    raw = (json.dumps(cfg, indent=2, sort_keys=True) + '\n').encode()
    resource.setrlimit(resource.RLIMIT_AS, (cfg['memory_bytes'],) * 2)
    base = Path(cfg['output'])
    runs = cfg['runs']
    if len(runs) != len(set(runs)) or not all(re.fullmatch(r'[SED]RR\d+', run) for run in runs):
        raise ValueError('Expected unique SRA run accessions')
    if cfg['positive_control']['run'] not in runs:
        raise ValueError('Positive control run must be included')
    seeds = {}
    for name, seq in read_fasta(Path(cfg['seed_proteins'])).items():
        seeds.setdefault(seq.removesuffix('*'), []).append(name)
    with (base / 'search.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        record = base / 'executed_config.json'
        if record.exists() and record.read_bytes() != raw:
            raise ValueError('Choose a fresh output directory when changing the job configuration')
        for run in runs:
            summary = base / run / 'summary.json'
            if summary.exists() and json.loads(summary.read_text()).get('include_identical') is not args.include_identical:
                raise ValueError(f'Choose a fresh output directory: incompatible identity policy for {run}')
        if not record.exists():
            record.write_bytes(raw)
        (base / 'search.pid').write_text(str(os.getpid()) + '\n')
        first = cfg['positive_control']['run']
        for run in [first, *(r for r in runs if r != first)]:
            if not (base / run / 'summary.json').exists():
                search_run(cfg, run, seeds, base)
            publish(base, runs)


if __name__ == '__main__':
    main()
