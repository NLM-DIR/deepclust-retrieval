#!/usr/bin/env python3
"""Search ClusteredNR and NR, then expand, re-search and compare hit accessions."""
import argparse
import csv
import collections
import json
import shlex
import subprocess
import sys
from pathlib import Path


def run(command, log):
    with log.open('w') as handle:
        subprocess.run([str(x) for x in command], stdout=handle, stderr=subprocess.STDOUT, check=True)


def submission(python, runner, config):
    result = subprocess.check_output([python, runner, 'submit', '--config', config], text=True)
    decoder = json.JSONDecoder()
    for i, char in enumerate(result):
        if char != '{':
            continue
        try:
            value, end = decoder.raw_decode(result[i:])
        except json.JSONDecodeError:
            continue
        if isinstance(value, dict) and 'run' in value and 'merge_job_id' in value:
            return value
    raise RuntimeError('Shard submission did not return run and merge job IDs: ' + result)


def hit_pairs(path):
    with path.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not {'qseqid', 'sseqid'}.issubset(reader.fieldnames or []):
            raise ValueError('Missing query or subject field: ' + str(path))
        return {(row['qseqid'], row['sseqid']) for row in reader}


def query_member_pairs(representative_hits, membership):
    queries_by_representative = collections.defaultdict(set)
    for query, representative in hit_pairs(representative_hits):
        queries_by_representative[representative].add(query)
    pairs = set()
    with membership.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not {'representative_accession', 'member_accession'}.issubset(reader.fieldnames or []):
            raise ValueError('Membership table lacks representative or member accession')
        for row in reader:
            representative = row['representative_accession']
            if representative not in queries_by_representative:
                raise ValueError('Unexpected representative in membership: ' + representative)
            pairs.update((query, row['member_accession']) for query in queries_by_representative[representative])
    return pairs


def fasta_sequences(path):
    sequences = {}
    identifier = None
    parts = []
    with path.open() as handle:
        for line in handle:
            if line.startswith('>'):
                if identifier is not None:
                    sequences[identifier] = ''.join(parts)
                identifier, parts = line[1:].split()[0], []
                if identifier in sequences:
                    raise ValueError('Duplicate FASTA accession: ' + identifier)
            else:
                parts.append(line.strip())
    if identifier is not None:
        sequences[identifier] = ''.join(parts)
    return sequences


def finish(config):
    out = Path(config['output_dir'])
    out.mkdir(parents=True, exist_ok=True)
    if (out / 'complete.json').exists():
        raise FileExistsError('Comparison already complete; choose another output directory')
    rep, full = Path(config['representative_run']), Path(config['full_run'])
    rm, fm = (json.loads((p / 'manifest.json').read_text()) for p in (rep, full))
    for p in (rep, full):
        if json.loads((p / 'summary.json').read_text())['status'] != 'complete':
            raise RuntimeError('Search did not complete: ' + str(p))
    if rm['query_sha256'] != fm['query_sha256'] or rm['diamond_sha256'] != fm['diamond_sha256']:
        raise ValueError('Query or DIAMOND executable differs between searches')
    if rm['search_settings'] != fm['search_settings'] or rm['columns'] != fm['columns']:
        raise ValueError('Search settings or output columns differ')
    nr_letters = fm['full_database_letters']
    if rm.get('effective_database_letters', rm['full_database_letters']) != nr_letters or fm.get('effective_database_letters', nr_letters) != nr_letters:
        raise ValueError('Both searches must use the full NR size')
    expand = Path(__file__).with_name('clustered_nr_expand.py')
    expansion = out / 'expansion'
    run([config['python'], expand, '--hits', rep / 'diamond.with_headers.tsv',
         '--membership-db', config['membership_db'], '--nr-db', config['nr_db'],
         '--blastdbcmd', config['blastdbcmd'], '--output-dir', expansion], out / 'expand.log')
    fasta = expansion / 'members.faa'
    database = out / 'expanded_members'
    diamond = rep / 'diamond-blast'
    candidates = query_member_pairs(rep / 'diamond.with_headers.tsv', expansion / 'membership.tsv')
    query_ids = set(fasta_sequences(rep / 'query.faa'))
    if not query_ids:
        raise ValueError('Query FASTA is empty')
    settings = fm['search_settings']
    command = [diamond, 'blastp', '--query', rep / 'query.faa', '--db', database,
               '--threads', str(fm['threads']), '--' + settings['sensitivity'], '--evalue', str(settings['evalue']),
               '--max-target-seqs', str(settings['max_target_seqs']), '--max-hsps', str(settings['max_hsps']),
               '--block-size', str(settings['block_size']), '--index-chunks', str(settings['index_chunks']),
               '--dbsize', str(nr_letters), '--tmpdir', out / 'scratch', '--out', out / 'expanded_hits.tsv',
               '--outfmt', '6'] + fm['columns']
    if settings['no_ranking']:
        command.append('--no-ranking')
    (out / 'scratch').mkdir(exist_ok=True)
    if candidates:
        run([diamond, 'makedb', '--in', fasta, '--db', database], out / 'makedb.log')
        run(command, out / 'diamond.log')
    else:
        (out / 'expanded_hits.tsv').write_text('')
        (out / 'makedb.log').write_text('No representative hits; no member database was built.\n')
        (out / 'diamond.log').write_text('No representative hits; no member search was run.\n')
    headered = out / 'expanded_hits.with_headers.tsv'
    with headered.open('w') as target, (out / 'expanded_hits.tsv').open() as source:
        target.write('\t'.join(fm['columns']) + '\n')
        for line in source:
            target.write(line)
    selected = out / 'expanded_hits.selected_clusters.with_headers.tsv'
    with headered.open(newline='') as source, selected.open('w', newline='') as target:
        reader = csv.DictReader(source, delimiter='\t')
        writer = csv.DictWriter(target, fieldnames=reader.fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in reader:
            if (row['qseqid'], row['sseqid']) in candidates:
                writer.writerow(row)
    direct, expanded = hit_pairs(full / 'diamond.with_headers.tsv'), hit_pairs(selected)
    if any(query not in query_ids for query, _ in direct | expanded | candidates):
        raise ValueError('Hit query ID is missing from query FASTA')
    groups = {'both': direct & expanded, 'full_only': direct - expanded, 'expanded_only': expanded - direct}
    for label, pairs in groups.items():
        with (out / (label + '.tsv')).open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['qseqid', 'sseqid'])
            writer.writerows(sorted(pairs))
    full_ids = {subject for _, subject in direct}
    ids_file = out / 'full_hit_accessions.txt'
    ids_file.write_text(''.join(x + '\n' for x in sorted(full_ids)))
    full_fasta = out / 'full_hit_sequences.faa'
    with full_fasta.open('w') as fasta, (out / 'full_hit_retrieval.log').open('w') as log:
        if full_ids:
            command_fetch = [config['blastdbcmd'], '-db', config['nr_db'], '-dbtype', 'prot',
                             '-entry_batch', str(ids_file), '-target_only', '-outfmt', '%a\t%s']
            process = subprocess.Popen(command_fetch, stdout=subprocess.PIPE, stderr=log, text=True)
            for line in process.stdout:
                accession, sequence = line.rstrip('\n').split('\t', 1)
                fasta.write('>' + accession + '\n' + sequence + '\n')
            if process.wait():
                raise RuntimeError('Full-hit retrieval failed; inspect full_hit_retrieval.log')
    full_sequences = fasta_sequences(full_fasta)
    expanded_sequences = fasta_sequences(expansion / 'members.faa')
    unresolved = (full_ids - full_sequences.keys()) | ({s for _, s in expanded} - expanded_sequences.keys())
    (out / 'missing_hit_sequences.txt').write_text(''.join(x + '\n' for x in sorted(unresolved)))
    if unresolved:
        raise RuntimeError('Sequences missing for comparison; see missing_hit_sequences.txt')
    direct_seqs = {(query, full_sequences[subject]) for query, subject in direct}
    expanded_seqs = {(query, expanded_sequences[subject]) for query, subject in expanded}
    seq_groups = {'both': len(direct_seqs & expanded_seqs), 'full_only': len(direct_seqs - expanded_seqs),
                  'expanded_only': len(expanded_seqs - direct_seqs)}
    direct_by_query = collections.defaultdict(set); expanded_by_query = collections.defaultdict(set)
    candidates_by_query = collections.Counter()
    for q, s in direct: direct_by_query[q].add(s)
    for q, s in expanded: expanded_by_query[q].add(s)
    for q, _ in candidates: candidates_by_query[q] += 1
    per_query = {}
    for query in sorted(query_ids):
        d = direct_by_query[query]; e = expanded_by_query[query]
        ds = {full_sequences[s] for s in d}; es = {expanded_sequences[s] for s in e}
        per_query[query] = {'candidate_members': candidates_by_query[query],
                            'accessions': {'both': len(d & e), 'full_only': len(d - e), 'expanded_only': len(e - d)},
                            'sequences': {'both': len(ds & es), 'full_only': len(ds - es), 'expanded_only': len(es - ds)}}
    summary = {'status': 'complete', 'comparison': 'exact query and subject accession',
               'counts': {key: len(value) for key, value in groups.items()},
               'sequence_comparison': 'exact full amino-acid strings per query', 'sequence_counts': seq_groups,
               'per_query': per_query, 'selected_cluster_hits': str(selected),
               'nr_database_letters': nr_letters, 'diamond_command': [str(x) for x in command],
               'representative_run': str(rep), 'full_run': str(full)}
    (out / 'complete.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))


def submit(config):
    runner = Path(__file__).resolve().parents[3] / 'scripts/deepclust/search/search_diamond_shards.py'
    output = Path(config['output_dir'])
    output.mkdir(parents=True, exist_ok=True)
    receipt = output / 'submission.json'
    if receipt.exists() or (output / 'followup_config.json').exists():
        raise FileExistsError('Submission already recorded; do not submit a duplicate')
    rep_settings = json.loads(Path(config['representative_config']).read_text())
    full_settings = json.loads(Path(config['full_config']).read_text())
    for key in ('query', 'diamond', 'threads', 'search_settings', 'effective_database_letters'):
        if key not in rep_settings or rep_settings[key] != full_settings.get(key):
            raise ValueError('Shard configurations differ or omit ' + key)
    if config['threads'] != full_settings['threads']:
        raise ValueError('Follow-up thread count differs from search thread count')
    rep = submission(config['python'], runner, config['representative_config'])
    receipt.write_text(json.dumps({'representative': rep, 'status': 'representative_submitted'}, indent=2) + '\n')
    full = submission(config['python'], runner, config['full_config'])
    receipt.write_text(json.dumps({'representative': rep, 'full': full, 'status': 'searches_submitted'}, indent=2) + '\n')
    follow = dict(config, representative_run=rep['run'], full_run=full['run'])
    follow_path = output / 'followup_config.json'
    if follow_path.exists():
        raise FileExistsError('Follow-up configuration already exists')
    follow_path.write_text(json.dumps(follow, indent=2) + '\n')
    scheduler = json.loads(Path(config['full_config']).read_text())['scheduler']
    script = output / 'followup.sh'
    script.write_text('#!/bin/bash\nset -eu\nexec ' + ' '.join(map(shlex.quote,
        [config['python'], str(Path(__file__).resolve()), 'finish', '--config', str(follow_path)])) + '\n')
    command = [scheduler['qsub'], '-clear', '-terse', '-P', scheduler['project'], '-q', scheduler['queue'],
               '-S', scheduler['shell'], '-wd', str(output), '-o', str(output), '-e', str(output),
               '-N', 'clustered_nr_compare', '-hold_jid', rep['merge_job_id'] + ',' + full['merge_job_id'],
               '-pe', scheduler['parallel_environment'], str(config['threads']), '-l', scheduler['worker_resources'], str(script)]
    job_id = subprocess.check_output(command, text=True).strip()
    state = {'representative': rep, 'full': full, 'followup_job_id': job_id, 'status': 'submitted'}
    receipt.write_text(json.dumps(state, indent=2) + '\n')
    print(json.dumps(state, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['submit', 'finish'])
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    if args.stage == 'submit':
        submit(config)
    else:
        finish(config)


if __name__ == '__main__':
    main()
