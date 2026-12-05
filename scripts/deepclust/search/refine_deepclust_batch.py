#!/usr/bin/env python3
"""Re-search DeepClust cluster members for multiple query proteins."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path


def fasta_ids(path):
    seen = set()
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                identifier = line[1:].split()[0]
                if identifier in seen:
                    raise ValueError('Duplicate FASTA ID: ' + identifier)
                seen.add(identifier)
    return seen


def fasta_hashes(path):
    hashes = {}; identifier = None; digest = None
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if identifier is not None: hashes[identifier] = digest.digest()
                identifier = line[1:].split()[0]
                if identifier in hashes: raise ValueError('Duplicate FASTA ID: ' + identifier)
                digest = hashlib.sha256()
            else:
                if digest is None: raise ValueError('Sequence precedes FASTA header')
                digest.update(line.strip().encode())
    if identifier is not None: hashes[identifier] = digest.digest()
    return hashes


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('query', 'expansion', 'members', 'representative-manifest', 'full-manifest', 'diamond', 'output', 'threads'):
        p.add_argument('--' + key, required=True)
    p.add_argument('--direct-hits', help='Optional full-search headered TSV for per-query accession comparison')
    a = p.parse_args()
    query, expansion, members, out = map(Path, (a.query, a.expansion, a.members, a.output))
    if out.exists() and any(out.iterdir()):
        raise FileExistsError('Output directory is not empty: ' + str(out))
    out.mkdir(parents=True, exist_ok=True)
    rm = json.loads(Path(a.representative_manifest).read_text())
    fm = json.loads(Path(a.full_manifest).read_text())
    digest = hashlib.sha256(query.read_bytes()).hexdigest()
    if rm['query_sha256'] != digest or fm['query_sha256'] != digest:
        raise ValueError('Query FASTA differs from search manifests')
    if rm['search_settings'] != fm['search_settings'] or rm['columns'] != fm['columns']:
        raise ValueError('Representative and full search settings or columns differ')
    queries = fasta_ids(query)
    if not queries: raise ValueError('Query FASTA is empty')
    candidates = set(); member_hashes = {}
    for row in rows(expansion):
        if not {'qseqid', 'cluster_id', 'member_id', 'member_sequence'}.issubset(row):
            raise ValueError('Expansion lacks query, cluster, member ID or sequence')
        if row['qseqid'] not in queries:
            raise ValueError('Expansion contains unknown query: ' + row['qseqid'])
        candidates.add((row['qseqid'], row['member_id']))
        digest = hashlib.sha256(row['member_sequence'].encode()).digest()
        existing = member_hashes.setdefault(row['member_id'], digest)
        if existing != digest: raise ValueError('Conflicting sequences for member: ' + row['member_id'])
    if fasta_hashes(members) != member_hashes:
        raise ValueError('Member FASTA IDs or sequences do not match expansion; inspect the source files')
    diamond = Path(a.diamond)
    if subprocess.check_output([str(diamond),'version'],text=True).strip() != fm['diamond_version']:
        raise ValueError('DIAMOND version differs from the search manifest')
    settings = fm['search_settings']; columns = fm['columns']; raw = out / 'expanded_hits.tsv'
    full_search_letters = fm.get('effective_database_letters', fm['full_database_letters'])
    database = out / 'members'; scratch = out / 'scratch'; scratch.mkdir()
    def run(command, log):
        with log.open('w') as f: subprocess.run([str(x) for x in command], stdout=f, stderr=subprocess.STDOUT, check=True)
    if member_hashes:
        run([diamond,'makedb','--in',members,'--db',database],out/'makedb.log')
        cmd=[diamond,'blastp','--query',query,'--db',database,'--threads',a.threads,
             '--'+settings['sensitivity'],'--evalue',str(settings['evalue']),
             '--max-target-seqs',str(settings['max_target_seqs']),'--max-hsps',str(settings['max_hsps']),
             '--block-size',str(settings['block_size']),'--index-chunks',str(settings['index_chunks']),
             '--dbsize',str(full_search_letters),'--tmpdir',scratch,'--out',raw,'--outfmt','6']+columns
        if settings['no_ranking']: cmd.append('--no-ranking')
        run(cmd,out/'diamond.log')
    else:
        raw.write_text('');cmd=[]
    selected = set(); raw_count = 0; selected_count = 0
    with raw.open(newline='') as f, (out/'expanded_hits.selected_clusters.with_headers.tsv').open('w',newline='') as g:
        reader=csv.DictReader(f, fieldnames=columns, delimiter='\t')
        writer=csv.DictWriter(g,fieldnames=columns,delimiter='\t',lineterminator='\n');writer.writeheader()
        for row in reader:
            raw_count+=1;pair=(row['qseqid'],row['sseqid'])
            if pair in candidates: writer.writerow(row);selected.add(pair);selected_count+=1
    direct=set()
    if a.direct_hits:
        for row in rows(Path(a.direct_hits)):
            if row['qseqid'] not in queries: raise ValueError('Direct hit has unknown query')
            direct.add((row['qseqid'],row['sseqid']))
    d=collections.Counter(q for q,_ in direct);e=collections.Counter(q for q,_ in selected)
    both=collections.Counter(q for q,_ in direct & selected);cand=collections.Counter(q for q,_ in candidates)
    summary={'status':'complete','query_count':len(queries),'candidate_accessions':len(member_hashes),
             'raw_alignment_rows':raw_count,'selected_alignment_rows':selected_count,
             'per_query':{q:{'candidate_members':cand[q],'expanded_hits':e[q],
                            'full_hits':d[q] if a.direct_hits else None,
                            'both':both[q] if a.direct_hits else None,
                            'full_only':d[q]-both[q] if a.direct_hits else None,
                            'expanded_only':e[q]-both[q] if a.direct_hits else None} for q in sorted(queries)},
             'comparison':'exact query and subject accession; no sequence-level deduplication',
             'full_database_letters':full_search_letters,'command':[str(x) for x in cmd]}
    (out/'complete.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__': main()
