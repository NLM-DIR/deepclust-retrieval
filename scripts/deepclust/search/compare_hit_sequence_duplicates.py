#!/usr/bin/env python3
"""Verify equal-statistic DIAMOND hits by full sequence, retaining original rows."""

import argparse
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import hashlib
import json
import mmap
from pathlib import Path
import struct
import time


ALPHABET = b'-ABCDEFGHIKLMNPQRSTVWXYZU*OJ'


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


class Volume:
    """Read protein BLAST v4/v5 offsets; require exact title match on lookup.

    Binary search is only an optimization for ordered titles. Failure is an
    unresolved lookup, never proof of absence. No sequence normalization occurs.
    """
    def __init__(self, prefix, map_sequences=True):
        self.files = [open(str(prefix) + ext, 'rb') for ext in ('.pin', '.phr', '.psq')]
        self.pin, self.phr = [mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) for f in self.files[:2]]
        self.psq = mmap.mmap(self.files[2].fileno(), 0, access=mmap.ACCESS_READ) if map_sequences else None
        version, kind = struct.unpack_from('>II', self.pin)
        if version not in (4, 5) or kind != 1:
            raise ValueError('Unsupported protein BLAST format')
        at = 12 if version == 5 else 8
        for _ in range(3 if version == 5 else 2):
            n = self.u32(at); at += 4 + n
        self.count = self.u32(at)
        self.headers = at + 16
        self.sequences = self.headers + 4 * (self.count + 1)
        if self.sequences + 4 * (self.count + 1) != len(self.pin):
            raise ValueError('Unexpected offset table size')
        if self.u32(self.headers + 4 * self.count) != len(self.phr):
            raise ValueError('Header terminal offset mismatch')
        if self.u32(self.sequences + 4 * self.count) != self.files[2].seek(0, 2):
            raise ValueError('Sequence terminal offset mismatch')

    def u32(self, at):
        return struct.unpack_from('>I', self.pin, at)[0]

    def title(self, oid):
        begin, end = (self.u32(self.headers + 4 * (oid + n)) for n in (0, 1))
        data = self.phr[begin:end]
        if data[:7] != b'\x30\x80\x30\x80\xa0\x80\x1a':
            raise ValueError('Unexpected ASN.1 title structure')
        n = data[7]; start = 8
        if n & 128:
            width = n & 127
            if not 1 <= width <= 4:
                raise ValueError('Invalid ASN.1 title length')
            n = int.from_bytes(data[start:start + width], 'big'); start += width
        return data[start:start + n].decode('utf-8').split()[0]

    def find(self, accession):
        lo, hi = 0, self.count
        while lo < hi:
            mid = (lo + hi) // 2
            name = self.title(mid)
            if name < accession:
                lo = mid + 1
            elif name > accession:
                hi = mid
            else:
                return mid
        return None

    def sequence(self, oid):
        if self.psq is None:
            raise ValueError('Sequence mapping was not requested')
        begin, end = (self.u32(self.sequences + 4 * (oid + n)) for n in (0, 1))
        encoded = self.psq[begin:end]
        if not encoded or encoded[-1] != 0 or 0 in encoded[:-1]:
            raise ValueError('Invalid sequence terminator')
        if any(c >= len(ALPHABET) for c in encoded[:-1]):
            raise ValueError('Unknown encoded amino acid')
        return bytes(ALPHABET[c] for c in encoded[:-1]).decode('ascii')

    def close(self):
        for m in (self.pin, self.phr, self.psq):
            if m is not None:m.close()
        for f in self.files:
            f.close()


def extract(task):
    index, prefix, wanted = task
    volume = Volume(prefix)
    result = []
    try:
        for accession, length in sorted(wanted.items()):
            oid = volume.find(accession)
            if oid is None:
                result.append(dict(accession=accession, volume=index, status='title_lookup_unresolved'))
                continue
            seq = volume.sequence(oid)
            if len(seq) != length:
                raise ValueError('Sequence length disagrees with DIAMOND: ' + accession)
            result.append(dict(accession=accession, volume=index, oid=oid, sequence=seq,
                               sha256=hashlib.sha256(seq.encode('ascii')).hexdigest(), status='verified'))
    finally:
        volume.close()
    return result


def classify(hit_rows, expanded, sequences):
    groups = collections.defaultdict(list)
    columns = list(hit_rows[0])
    for row in hit_rows:
        groups[tuple(row[k] for k in columns if k != 'sseqid')].append(row['sseqid'])
    pairs, collapsed, explained = {}, set(), set()
    nonidentical_groups = 0
    for members in groups.values():
        if len(members) < 2:
            continue
        by_seq = collections.defaultdict(list)
        for accession in members:
            if accession in sequences:
                by_seq[sequences[accession]].append(accession)
        if len(by_seq) > 1:
            nonidentical_groups += 1
        for sequence, ids in by_seq.items():
            retained = min(ids, key=lambda x: (x not in expanded, x))
            supported = set(ids) & expanded
            for accession in ids:
                pairs[accession] = (retained, len(ids), bool(supported))
                if accession != retained:
                    collapsed.add(accession)
                if accession not in expanded and supported:
                    explained.add(accession)
    return groups, pairs, collapsed, explained, nonidentical_groups


def write_tsv(path, columns, data):
    with open(path, 'w') as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args(); start = time.time()
    config = json.loads(Path(args.config).read_text())
    out = Path(config['output']); out.mkdir(exist_ok=True)
    hits = rows(config['direct_hits']); columns = list(hits[0])
    if len({r['sseqid'] for r in hits}) != len(hits):
        raise ValueError('This analysis requires one direct row per subject')
    expansion_sequences = {}
    for r in rows(config['source_expansion']):
        a, sequence = r['member_id'], r['member_sequence']
        if a in expansion_sequences and expansion_sequences[a] != sequence:
            raise ValueError('Conflicting expansion sequences: ' + a)
        expansion_sequences[a] = sequence
    expanded = set(expansion_sequences)
    groups, _, _, _, _ = classify(hits, expanded, {})
    candidates = {a for ids in groups.values() if len(ids) > 1 for a in ids}
    lengths = {r['sseqid']: int(r['slen']) for r in hits}
    manifest = json.loads(Path(config['manifest']).read_text())
    cache = out / 'candidate_sequences.jsonl'
    records = []
    if cache.exists():
        if sha(cache) != config.get('reuse_sequence_cache_sha256'):
            raise ValueError('Existing sequence cache requires its explicit current SHA256 in configuration')
        with open(cache) as f:
            records = [json.loads(line) for line in f]
        if len({r['accession'] for r in records}) != len(records):
            raise ValueError('Duplicate cached accession')
        for r in records:
            if r['accession'] not in candidates or r['status'] != 'verified':
                raise ValueError('Unexpected cached record')
            if len(r['sequence']) != lengths[r['accession']] or hashlib.sha256(r['sequence'].encode()).hexdigest() != r['sha256']:
                raise ValueError('Cached sequence integrity failure')
    cached = {r['accession'] for r in records}
    tasks = []
    source_files = []
    found = set()
    for i, v in enumerate(manifest['volumes']):
        path = Path(config['run']) / ('shard_%02d' % i) / 'hits.tsv'
        with open(path) as f:
            local = {r[1] for r in csv.reader(f, delimiter='\t')} & candidates
        if found & local:
            raise ValueError('Candidate occurs in multiple source volumes')
        found.update(local)
        if local:
            for ext in ('.pin', '.phr', '.psq'):
                path = Path(v['prefix'] + ext); st = path.stat()
                source_files.append(dict(path=str(path), bytes=st.st_size, mtime_ns=st.st_mtime_ns))
            for record in records:
                if record['accession'] in local and record['volume'] != i:
                    raise ValueError('Cached source volume mismatch')
        if local - cached:
            tasks.append((i, v['prefix'], {a: lengths[a] for a in local - cached}))
    if found != candidates:
        raise ValueError('Shard provenance does not cover candidate set')
    with open(cache, 'a') as f, ProcessPoolExecutor(max_workers=config['workers']) as pool:
        futures = [pool.submit(extract, task) for task in tasks]
        for n, future in enumerate(as_completed(futures), 1):
            batch = future.result()
            records.extend(batch)
            for r in batch:
                f.write(json.dumps(r) + '\n')
            f.flush()
            if n % config['progress_every_volumes'] == 0:
                print(json.dumps(dict(stage='extracting',volumes=n,total_volumes=len(tasks),records=len(records))),flush=True)
    seqs = {r['accession']: r['sequence'] for r in records if r['status'] == 'verified'}
    for a in set(seqs) & expanded:
        if seqs[a] != expansion_sequences[a]:
            raise ValueError('BLAST and saved Parquet expansion sequence differ: ' + a)
    for source in source_files:
        st = Path(source['path']).stat()
        if (st.st_size, st.st_mtime_ns) != (source['bytes'], source['mtime_ns']):
            raise ValueError('Source BLAST file changed during extraction')
    groups, pairs, collapsed, explained, nonidentical = classify(hits, expanded, seqs)
    direct = {r['sseqid'] for r in hits}; common = direct & expanded
    categories = {r['sseqid']: r['comparison_status'] for r in rows(config['direct_only_mapping'])}
    audit = []
    for row in hits:
        a = row['sseqid']
        if a not in candidates:
            continue
        retained, count, supported = pairs.get(a, ('', 0, False))
        audit.append(dict(row, sequence_sha256=hashlib.sha256(seqs[a].encode()).hexdigest() if a in seqs else '',
                          retained_accession=retained, equal_sequence_group_size=count,
                          represented_in_expansion=int(supported), direct_only_explained=int(a in explained),
                          removed_in_collapsed_comparison=int(a in collapsed)))
    audit_columns = columns + ['sequence_sha256', 'retained_accession', 'equal_sequence_group_size',
                               'represented_in_expansion', 'direct_only_explained', 'removed_in_collapsed_comparison']
    write_tsv(out/'candidate_audit.tsv', audit_columns, audit)
    write_tsv(out/'direct_hits_sequence_collapsed.tsv', columns, (r for r in hits if r['sseqid'] not in collapsed))
    write_tsv(out/'direct_only_remaining.tsv', columns + ['comparison_status'],
              (dict(r, comparison_status=categories[r['sseqid']]) for r in hits if r['sseqid'] not in expanded and r['sseqid'] not in explained))
    remaining = direct - expanded - explained
    collapsed_direct = direct - collapsed
    statistic_only_cross = {a for ids in groups.values() if set(ids)&expanded for a in ids if a not in expanded}
    summary = dict(status='complete' if len(seqs)==len(candidates) else 'incomplete_sequence_validation',
        direct_accessions=len(direct), expanded_accessions=len(expanded), common_accessions=len(common),
        direct_only_accessions=len(direct-expanded), identical_statistics_groups=sum(len(v)>1 for v in groups.values()),
        candidate_accessions=len(candidates), sequences_verified=len(seqs), unresolved=len(candidates-set(seqs)),
        cached_sequences_reused=len(cached), newly_extracted_sequences=len(seqs)-len(cached),
        candidate_sequences_matching_saved_expansion=len(set(seqs)&expanded),
        identical_statistics_groups_with_different_sequences=nonidentical,
        confirmed_redundant_rows=len(collapsed), direct_only_explained=len(explained), direct_only_remaining=len(remaining),
        statistic_only_direct_only_candidates_with_expansion_match=len(statistic_only_cross),
        statistic_only_candidates_not_confirmed_by_full_sequence=len(statistic_only_cross-explained),
        redundant_direct_only_copies_without_expansion_match=len(collapsed-explained),
        removed_by_original_category=dict(collections.Counter(categories.get(a,'common_accession') for a in collapsed)),
        explained_by_original_category=dict(collections.Counter(categories[a] for a in explained)),
        remaining_by_original_category=dict(collections.Counter(categories[a] for a in remaining)),
        coverage_after_excluding_explained_copies_percent=100*len(common)/(len(direct)-len(explained)),
        fully_collapsed_direct_rows=len(collapsed_direct), fully_collapsed_common=len(collapsed_direct&expanded),
        fully_collapsed_direct_only=len(collapsed_direct-expanded),
        fully_collapsed_remaining_by_category=dict(collections.Counter(categories[a] for a in collapsed_direct-expanded)),
        fully_collapsed_missing_accessions=sorted(a for a in collapsed_direct-expanded if categories[a]=='accession_absent_from_sequence_parquet'),
        fully_collapsed_coverage_percent=100*len(collapsed_direct&expanded)/len(collapsed_direct),
        method='Exact equality of all reported hit fields except sseqid prefilters candidates; complete decoded amino-acid strings must then match exactly. No residue normalization, trimming or reduced alphabet. Keep an expanded accession when available, then lexicographically smallest accession. Equality is scoped to statistic groups.',
        limitations='Not a global sequence deduplication: differing-statistic pairs and expansion-only proteins were not sequence-compared. Collapsing accessions does not discard their source mappings. Binary title-search failures are unresolved, never absence.',
        config=config, input_sha256={k:sha(config[k]) for k in ('direct_hits','source_expansion','manifest','direct_only_mapping')},
        source_file_fingerprints=source_files,
        script_sha256=sha(__file__), config_sha256=sha(args.config),
        output_sha256={p.name:sha(p) for p in (cache,out/'candidate_audit.tsv',out/'direct_hits_sequence_collapsed.tsv',out/'direct_only_remaining.tsv')},
        elapsed_seconds=time.time()-start)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('config','input_sha256','output_sha256','source_file_fingerprints')},indent=2),flush=True)


if __name__ == '__main__':
    main()
