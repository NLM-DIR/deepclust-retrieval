#!/usr/bin/env python3
"""Compare a revised merge using cached full sequences and verified replay sequences."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume, rows, sha
from scripts.deepclust.search.refine_expanded_hits import compare_sequences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    out = Path(config['output'])
    out.mkdir(exist_ok=True)
    if (out/'complete.json').exists():
        raise ValueError('Completed comparison exists')
    cache_receipt = json.loads(Path(config['sequence_cache_receipt']).read_text())
    if sha(config['sequence_cache']) != cache_receipt['output_sha256'][Path(config['sequence_cache']).name]:
        raise ValueError('Cached sequences changed')
    full_rows = rows(config['merged_hits'])
    full_hits = {r['sseqid']:r for r in full_rows}
    if len(full_hits) != len(full_rows):
        raise ValueError('Expected one HSP per subject')
    expanded = {}
    for r in rows(config['expansion']):
        a, seq = r['member_id'], r['member_sequence']
        if a in expanded and expanded[a] != seq:
            raise ValueError('Conflicting expanded sequence')
        expanded[a] = seq
    filtered_ids = {r['sseqid'] for r in rows(config['filtered_hits'])}
    full = {}
    with open(config['sequence_cache']) as stream:
        for line in stream:
            r = json.loads(line)
            full[r['accession']] = r['sequence']
    original_sequences = set(full.values())
    if not set(full) <= set(full_hits):
        raise ValueError('Original cached accessions are absent from new merge')
    missing = set(full_hits) - set(full)
    added_ids = set(missing)
    provenance = []
    known = {r['accession']:r for r in json.loads(Path(config['source_presence']).read_text())['records']}
    selection = json.loads(Path(config['selection_manifest']).read_text())
    for source in selection['sources']:
        if not source['replay']:
            continue
        if sha(source['source']) != source['sha256']:
            raise ValueError('Selected replay checksum changed')
        with open(source['source']) as stream:
            requested = {r[1] for r in csv.reader(stream, delimiter='\t')} & missing
        if not requested:
            continue
        volume = Volume(source['volume'])
        try:
            for accession in sorted(requested):
                saved = known.get(accession, {})
                oid = saved['oid'] if saved.get('source_volume') == source['volume'] else volume.find(accession)
                if oid is None or volume.title(oid) != accession:
                    raise ValueError('Exact accession lookup failed: '+accession)
                sequence = volume.sequence(oid)
                full[accession] = sequence
                provenance.append(dict(accession=accession,source_volume=source['volume'],oid=oid,
                                       sequence=sequence,sha256=hashlib.sha256(sequence.encode()).hexdigest()))
                missing.remove(accession)
        finally:
            volume.close()
    if missing:
        raise ValueError('Unresolved source sequences')
    for accession, seq in full.items():
        if len(seq) != int(full_hits[accession]['slen']):
            raise ValueError('Sequence length mismatch')
        if accession in expanded and expanded[accession] != seq:
            raise ValueError('Same accession has different source/Parquet sequences')
    F, E, R = set(full.values()), set(expanded.values()), {expanded[a] for a in filtered_ids}
    groups = defaultdict(list)
    for accession, seq in full.items():
        groups[seq].append(accession)
    aliases = {a:sorted(groups[expanded[a]]) for a in sorted(filtered_ids-set(full)) if expanded[a] in F}
    result = dict(status='complete',comparison_unit='literal complete amino-acid strings; no normalization',
        full_accessions=len(full),full_unique_sequences=len(F),duplicate_accession_copies=len(full)-len(F),
        expanded_accessions=len(expanded),expanded_unique_sequences=len(E),filtered_accessions=len(filtered_ids),
        filtered_unique_sequences=len(R),
        accession_comparison=dict(expanded_common=len(set(full)&expanded.keys()),expanded_only=len(expanded.keys()-full.keys()),
            full_only_vs_expanded=len(full.keys()-expanded.keys()),filtered_common=len(full.keys()&filtered_ids),
            filtered_only=len(filtered_ids-full.keys()),full_only_vs_filtered=len(full.keys()-filtered_ids)),
        sequence_comparison=dict(expanded_common=len(F&E),expanded_only=len(E-F),full_only_vs_expanded=len(F-E),
            filtered_common=len(F&R),filtered_only=len(R-F),full_only_vs_filtered=len(F-R)),
        sequence_metrics=compare_sequences(F,R,E),filtered_accession_aliases=aliases,
        added_accessions=len(added_ids),added_unique_sequences=len(F-original_sequences),
        added_duplicate_copies=len(added_ids)-len(F-original_sequences),
        newly_added_full_only_sequences=[dict(sha256=hashlib.sha256(seq.encode()).hexdigest(),length=len(seq),accessions=sorted(groups[seq]))
                                         for seq in sorted((F-original_sequences)-E)],
        source_scope=dict(replayed_shards=sum(s['replay'] for s in selection['sources']),
                          unchanged_shards=sum(not s['replay'] for s in selection['sources']),
                          interpretation='Comparison uses the explicit selected-source manifest.'),
        input_sha256={k:sha(config[k]) for k in ('merged_hits','sequence_cache','sequence_cache_receipt','expansion','filtered_hits','source_presence','selection_manifest')},
        config_sha256=sha(args.config),script_sha256=sha(__file__))
    added_file = out/'added_sequences.json'
    added_file.write_text(json.dumps(provenance,indent=2)+'\n')
    result['added_sequences_sha256'] = sha(added_file)
    (out/'complete.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('input_sha256','newly_added_full_only_sequences')},indent=2))


if __name__ == '__main__':
    main()
