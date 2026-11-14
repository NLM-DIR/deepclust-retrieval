#!/usr/bin/env python3
"""Retain explicitly classified release metadata/DNA; inventory discarded assets."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import fcntl
import fnmatch
import gzip
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import tarfile
import time

from scripts.deepclust.common.cache_http_ranges import checksum
from scripts.deepclust.common.nucleotide_common import now, write_json
from scripts.deepclust.common.script_config import ArgumentParser


def matches(name, patterns):
    return any(fnmatch.fnmatchcase(name, pattern) or fnmatch.fnmatchcase(PurePosixPath(name).name, pattern)
               for pattern in patterns)


def classify(name, sample, source_name, policy):
    if matches(name, policy['nucleotide_patterns']):
        return 'nucleotide', 'explicit_nucleotide_filename'
    if sample.startswith(b'SQLite format 3\0'):
        return 'metadata', 'SQLite_database'
    if matches(name, policy['metadata_patterns']):
        return 'metadata', 'explicit_metadata_filename'
    if name.endswith('.index') and all(value in (9, 10, 13) or 32 <= value < 127 for value in sample):
        return 'metadata', 'text_offset_index'
    if matches(name, policy['script_patterns']):
        return 'discard', 'bundled_analysis_code'
    if matches(source_name, policy['documented_protein_files']):
        return 'discard', 'documented_protein_FASTA'
    if matches(source_name, policy['documented_analysis_archives']):
        return 'discard', 'documented_protein_profile_or_analysis_archive'
    return 'review', 'unclassified_component_retained_for_review'


def safe_destination(output, source_id, name, kind):
    relative = PurePosixPath(name)
    if relative.is_absolute() or '..' in relative.parts:
        raise ValueError('Unsafe archive member: '+name)
    destination = output/kind/source_id/Path(*relative.parts)
    if not destination.resolve().is_relative_to(output.resolve()):
        raise ValueError('Archive member escapes retention cache')
    destination.parent.mkdir(parents=True, exist_ok=True)
    return destination


def validate_nucleotide(path):
    opener = gzip.open if path.name.endswith('.gz') else open
    records = bases = 0
    with opener(path, 'rt') as handle:
        length = 0
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if records and not length:
                    raise ValueError('Empty nucleotide FASTA record')
                records += 1; length = 0
            else:
                if not records or set(line.upper())-set('ACGTURYSWKMBDHVN'):
                    raise ValueError('Invalid nucleotide FASTA')
                length += len(line); bases += len(line)
    if not records or not length:
        raise ValueError('Empty nucleotide FASTA')
    return dict(records=records, bases=bases, sequence_kind='CDS' if '.ffn' in path.name else 'source_record_scope_not_yet_audited')


def inspect(download, policy, output, release_root):
    source = Path(download['path'])
    item = download['file']; source_id = str(item['id'])
    retained = []; inventory = []; unknown = []
    def member(name, size, stream):
        if (matches(name, policy.get('protein_fasta_patterns', [])) and
                (matches(item['name'], policy['documented_protein_files']) or
                 matches(item['name'], policy['documented_analysis_archives']))):
            destination = safe_destination(output, source_id, name+'.headers.txt.gz', 'metadata')
            temporary = destination.with_name('.retaining.'+destination.name)
            raw = gzip.GzipFile(fileobj=stream) if name.endswith('.gz') else stream
            records = 0
            with raw as inp, gzip.open(temporary, 'wb', compresslevel=policy['header_compression_level']) as out:
                for line in inp:
                    if line.startswith(b'>'):
                        out.write(line.rstrip(b'\r\n')+b'\n'); records += 1
            if not records:
                raise ValueError('Documented protein FASTA contains no headers')
            temporary.replace(destination)
            record = dict(name=name, bytes=size, disposition='metadata', reason='protein_headers_only',
                          path=str(destination.resolve()), retained_bytes=destination.stat().st_size,
                          sha256=checksum(destination, 'sha256'), protein_headers=records,
                          protein_sequences_retained=False)
            # The retained manifest's bytes field always describes the retained
            # file, so resume validation can check it after source removal.
            record['source_bytes'] = record['bytes']; record['bytes'] = record.pop('retained_bytes')
            retained.append(record); inventory.append(record)
            return
        sample = stream.read(min(size, policy['probe_bytes']))
        kind, reason = classify(name, sample, item['name'], policy)
        record = dict(name=name, bytes=size, disposition=kind, reason=reason,
                      inspected_prefix_sha256=hashlib.sha256(sample).hexdigest())
        if kind == 'review':
            unknown.append(name)
        if kind in ('metadata', 'nucleotide'):
            destination = safe_destination(output, source_id, name, kind)
            temporary = destination.with_name('.retaining.'+destination.name)
            digest = hashlib.sha256(); count = 0
            with temporary.open('wb') as out:
                out.write(sample); digest.update(sample); count += len(sample)
                for block in iter(lambda: stream.read(policy['copy_bytes']), b''):
                    out.write(block); digest.update(block); count += len(block)
            if count != size:
                raise ValueError('Truncated release member: '+name)
            if kind == 'nucleotide':
                record['nucleotide_validation'] = validate_nucleotide(temporary)
            temporary.replace(destination)
            record.update(path=str(destination.resolve()), sha256=digest.hexdigest())
            retained.append(record)
        inventory.append(record)
    if item['name'].endswith(('.tar.gz', '.tar.bz2', '.tar')):
        with tarfile.open(source, 'r|*') as archive:
            for entry in archive:
                if not entry.isfile():
                    inventory.append(dict(name=entry.name, bytes=entry.size, disposition='skip', reason='non_regular_member'))
                    continue
                with archive.extractfile(entry) as handle:
                    member(entry.name, entry.size, handle)
    else:
        with source.open('rb') as handle:
            member(item['name'], source.stat().st_size, handle)
    result = dict(completed=now(), source_sha256=download['sha256'], file=item,
                  policy_sha256=hashlib.sha256(json.dumps(policy, sort_keys=True).encode()).hexdigest(),
                  retained=retained, inventory=inventory, needs_review=unknown, raw_removed=False)
    # Deletion is limited to bytes this release downloader owns and only follows
    # a complete inventory and successful publication of every retained member.
    if policy['remove_owned_raw'] and download['owned'] and not unknown:
        if not source.resolve().is_relative_to(release_root.resolve()):
            raise ValueError('Refusing to remove a source outside this release job')
        # Publish the complete inventory before removing its source. A restart
        # can finish an authorized cleanup even if it interrupted the unlink.
        result['raw_removal_authorized'] = True
        checkpoint = release_root/'objects'/source_id/'inspection.complete.json'
        checkpoint.parent.mkdir(parents=True, exist_ok=True)
        write_json(checkpoint, result)
        source.unlink(); result['raw_removed'] = True
        write_json(checkpoint, result)
    return result


def run(release_root, output, policy_path, poll_seconds, follow):
    output.mkdir(parents=True, exist_ok=True)
    with (release_root/'inspection.worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        while True:
            policy = json.loads(policy_path.read_text())
            policy_digest = hashlib.sha256(json.dumps(policy, sort_keys=True).encode()).hexdigest()
            for receipt in sorted((release_root/'objects').glob('*/download.complete.json')):
                download = json.loads(receipt.read_text()); folder = receipt.parent
                completed = folder/'inspection.complete.json'
                if completed.exists():
                    saved = json.loads(completed.read_text())
                    if saved.get('raw_removal_authorized') and not saved.get('raw_removed'):
                        for record in saved['retained']:
                            path = Path(record['path'])
                            if path.stat().st_size != record['bytes'] or checksum(path, 'sha256') != record['sha256']:
                                raise ValueError('Retained metadata differs during cleanup recovery')
                        source = Path(download['path'])
                        if not download['owned'] or not source.resolve().is_relative_to(release_root.resolve()):
                            raise ValueError('Invalid cleanup recovery source')
                        if source.exists():
                            source.unlink()
                        saved['raw_removed'] = True; write_json(completed, saved)
                previous = [folder/name for name in ('inspection.complete.json', 'inspection.review.json', 'inspection.error.json')]
                if any(path.exists() and json.loads(path.read_text()).get('policy_sha256') == policy_digest for path in previous):
                    continue
                if not Path(download['path']).is_file():
                    # A previous successful policy already removed the owned raw
                    # asset. Preserve its receipt instead of inventing reinspection.
                    continue
                print(json.dumps(dict(updated=now(), stage='inspecting', file=download['file']['name'])), flush=True)
                try:
                    result = inspect(download, policy, output, release_root)
                    name = 'inspection.review.json' if result['needs_review'] else 'inspection.complete.json'
                    write_json(folder/name, result)
                except Exception as error:
                    write_json(folder/'inspection.error.json', dict(updated=now(), policy_sha256=policy_digest,
                               file=download['file'], error=repr(error)))
            complete = list((release_root/'objects').glob('*/inspection.complete.json'))
            done_ids = {path.parent.name for path in complete}
            review = [path for path in (release_root/'objects').glob('*/inspection.review.json') if path.parent.name not in done_ids]
            review_ids = {path.parent.name for path in review}
            errors = [path for path in (release_root/'objects').glob('*/inspection.error.json') if path.parent.name not in done_ids | review_ids]
            handled = done_ids | review_ids | {path.parent.name for path in errors}
            downloaded = {path.parent.name for path in (release_root/'objects').glob('*/download.complete.json')}
            status = dict(updated=now(), inspected_files=len(complete), review_files=len(review),
                          failed_files=len(errors), policy_sha256=policy_digest,
                          download_finished=(release_root/'download.finished.json').exists())
            write_json(release_root/'inspection.status.json', status)
            print(json.dumps(status), flush=True)
            if not follow or (status['download_finished'] and downloaded <= handled):
                return status
            time.sleep(poll_seconds)


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ('release-root', 'output', 'policy'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--poll-seconds', type=float, required=True)
    parser.add_argument('--follow', action='store_true')
    args = parser.parse_args()
    if args.poll_seconds <= 0:
        parser.error('poll-seconds must be positive')
    run(args.release_root, args.output, args.policy, args.poll_seconds, args.follow)


if __name__ == '__main__':
    main()
