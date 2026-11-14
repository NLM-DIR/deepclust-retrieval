#!/usr/bin/env python3
"""Prepare IMG Workspace batches, retrieve selected full scaffolds, or ingest exports.

Inputs and outputs are explicit. All original BLAST fields and one-to-many links
are retained. A browser session may be needed for live IMG access; a Data Portal
token is not an IMG browser session. See IMG_SCAFFOLDS.md for the export contract.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from collections import Counter, defaultdict
import csv
import fcntl
import hashlib
import io
import json
from pathlib import Path
import re
import sqlite3
import time
from urllib.parse import unquote

from scripts.deepclust.providers.img.img_cached_contigs import EXTRA, input_rows, lookup as bulk_lookup
from scripts.deepclust.providers.img.img_project_cache import ProjectCache, digest_file
from scripts.deepclust.providers.img.img_scaffold_cache import ScaffoldCache
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb, safe_url
from scripts.deepclust.common.nucleotide_common import Unresolved, fasta_records, jgi_native, jgi_project, now, write_json
from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting


class Taxa:
    """Keep conflicting aliases as unresolved, rather than choosing a new assembly."""
    def __init__(self, args, cache, bulk):
        self.args, self.cache, self.bulk = args, cache, bulk
        self.gold = sqlite3.connect(args.catalogue.resolve().as_uri() + '?mode=ro', uri=True) if args.catalogue else None
        if self.gold:
            self.gold.execute('BEGIN')  # One consistent read snapshot of the supplied metadata export.
        self.bulk_aliases = dict(bulk.db.execute('SELECT alias,project_key FROM aliases')) if bulk else {}
        self.target_aliases = defaultdict(set)
        for alias, taxon in cache.db.execute('SELECT alias,taxon FROM aliases WHERE release=?', (args.release,)):
            self.target_aliases[alias].add(taxon)
        self.explicit = defaultdict(set)
        self.memo = {}
        if args.taxon_map:
            with args.taxon_map.open() as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                if not {'project', 'taxon_oid'} <= set(reader.fieldnames or []):
                    raise ValueError('--taxon-map requires project and taxon_oid columns')
                for row in reader:
                    if not row['taxon_oid'].isdigit() or not row['project']:
                        raise ValueError('Invalid taxon-map row')
                    self.explicit[row['project']].add(row['taxon_oid'])

    def resolve(self, protein, row):
        native = jgi_native(protein)
        if not native or any(c.isspace() for c in native):
            raise Unresolved('invalid_gene_id', 'Use an exact native or DeepClust protein ID, without whitespace')
        project = row.get(self.args.project_column, '') if self.args.project_column else self.args.project
        project = project or (jgi_project(protein) if '_' in native and not native.startswith('loc_') else '')
        explicit = row.get(self.args.taxon_column, '') if self.args.taxon_column else self.args.taxon_id
        if explicit:
            if not explicit.isdigit():
                raise Unresolved('invalid_taxon', 'IMG taxon must be numeric')
            return native, project, explicit
        overrides = self.explicit.get(protein) or self.explicit.get(project)
        key = (project, native if native.isdigit() else '', tuple(sorted(overrides or ())))
        if key not in self.memo:
            if overrides:
                candidates = set(overrides)
            else:
                candidates = set(self.target_aliases.get(project, ()))
                if native.isdigit():
                    candidates.update(self.cache.gene_taxa(self.args.release, native))
                if re.fullmatch(r'(?:IMG_)?\d+', project):
                    candidates.add(project.removeprefix('IMG_'))
                if self.bulk:
                    found = self.bulk_aliases.get(project)
                    if found and re.fullmatch(r'IMG_\d+', found):
                        candidates.add(found[4:])
                if self.gold and project.startswith('Ga'):
                    found = self.gold.execute('SELECT img_taxon_ids FROM analysis_projects WHERE gold_id=?', (project,)).fetchone()
                    if found:
                        candidates.update(re.findall(r'\d+', found[0] or ''))
            self.memo[key] = candidates
        candidates = self.memo[key]
        if not candidates:
            if native.isdigit():
                return native, project, None  # IMG numeric gene IDs are globally unique.
            raise Unresolved('taxon_required', 'No official project-to-IMG-taxon mapping; supply --taxon-id/--taxon-map')
        if len(candidates) != 1:
            raise Unresolved('taxon_ambiguous', 'Conflicting IMG taxa: ' + ','.join(sorted(candidates)))
        return native, project, next(iter(candidates))


def official_mapping(args):
    """Normalized official table or GFF with explicit full-scaffold extents."""
    result = []
    if args.mapping:
        with args.mapping.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'taxon_oid', 'gene_id', 'scaffold_id', 'length'} <= set(reader.fieldnames or []):
                raise ValueError('Mapping TSV requires taxon_oid, gene_id, scaffold_id, length')
            for row in reader:
                if not row['taxon_oid'].isdigit() or not row['gene_id'] or not row['scaffold_id']:
                    raise ValueError('Invalid official mapping row')
                length = int(row['length'])
                if length <= 0:
                    raise ValueError('Official full scaffold length must be positive')
                result.append((row['taxon_oid'], row['gene_id'], row['scaffold_id'], length))
        return result, digest_file(args.mapping)
    if not args.gff or not args.taxon_id:
        raise ValueError('GFF import requires --gff and --taxon-id; otherwise supply --mapping')
    lengths, genes = {}, []
    with args.gff.open() as handle:
        for line in handle:
            if line.startswith('##FASTA'):
                break
            if line.startswith('##sequence-region '):
                _, scaffold, start, end = line.split()
                if start != '1':
                    raise ValueError('GFF sequence-region is not the entire scaffold from position 1')
                lengths[unquote(scaffold)] = int(end)
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9:
                continue
            scaffold = unquote(fields[0])
            if fields[2].lower() in ('region', 'scaffold', 'contig') and fields[3] == '1':
                length = int(fields[4])
                if scaffold in lengths and lengths[scaffold] != length:
                    raise ValueError('Conflicting official scaffold lengths')
                lengths[scaffold] = length
            if fields[2] != 'CDS':
                continue
            attributes = dict(x.split('=', 1) for x in fields[8].split(';') if '=' in x)
            for name in ('ID', 'protein_id', 'locus_tag', 'Name'):
                for gene in attributes.get(name, '').split(','):
                    if gene:
                        genes.append((unquote(gene), scaffold))
    for gene, scaffold in genes:
        if scaffold not in lengths:
            raise ValueError('GFF lacks an explicit full length for ' + scaffold + '; use a normalized official scaffold table')
        result.append((args.taxon_id, gene, scaffold, lengths[scaffold]))
    if not result:
        raise ValueError('No CDS-to-scaffold identifiers in GFF export')
    return result, digest_file(args.gff)


def ingest(args, cache, web):
    mappings, mapping_sha = official_mapping(args)
    by_scaffold = defaultdict(set)
    lengths = {}
    for taxon, gene, scaffold, length in mappings:
        key = (taxon, scaffold)
        if key in lengths and lengths[key] != length:
            raise ValueError('Conflicting full lengths in official mapping')
        lengths[key] = length
        by_scaffold[key].add(gene)
    if args.fasta_url:
        text, _ = web.request('get', args.fasta_url)
    else:
        text = args.fasta.read_text()
    if not text.lstrip().startswith('>'):
        raise ValueError('Expected an official scaffold FASTA export, not HTML or a login page')
    payload = {}
    for header, sequence in fasta_records(io.StringIO(text)):
        tokens = header.split()
        if len(tokens) >= 3 and tokens[0].isdigit() and tokens[1] == 'assembled':
            keys = [(tokens[0], tokens[2])]
        else:
            keys = [k for k in lengths if k[1] == tokens[0]]
        if len(keys) != 1 or keys[0] not in lengths:
            raise ValueError('Export scaffold header is unmapped or ambiguous across taxa: ' + tokens[0])
        key = keys[0]
        if key in payload:
            raise ValueError('Duplicate scaffold in FASTA export: ' + tokens[0])
        if len(sequence) != lengths[key]:
            raise ValueError('Full scaffold length mismatch: ' + tokens[0])
        from scripts.deepclust.common.nucleotide_common import validate_nucleotide
        validate_nucleotide(sequence)
        payload[key] = sequence
    # Validate the complete batch before publishing any sequence/mapping.
    if set(payload) != set(lengths):
        raise ValueError('FASTA export is missing scaffolds from the official mapping; batch not accepted')
    fasta_sha = hashlib.sha256(text.encode()).hexdigest()
    evidence = dict(method='official_IMG_Workspace_scaffold_export', mapping_sha256=mapping_sha,
                    fasta_sha256=fasta_sha, source=safe_url(args.source_url))
    for (taxon, scaffold), sequence in payload.items():
        cache.put(args.release, taxon, scaffold, sequence, lengths[(taxon, scaffold)],
                  by_scaffold[(taxon, scaffold)], safe_url(args.source_url), evidence)
    return dict(scaffolds=len(payload), gene_links=len(mappings), **evidence)


def run(args):
    fields, protein_column, iterator = input_rows(args)
    if args.taxon_column and args.taxon_column not in fields:
        raise ValueError('--taxon-column is not present in input')
    if args.project_column and args.project_column not in fields:
        raise ValueError('--project-column is not present in input')
    identity = dict(input=str((args.accessions or args.blast).resolve()),
        input_sha256=digest_file(args.accessions or args.blast), fields=fields, protein_column=protein_column,
        cache=str(args.cache.resolve()), release=args.release, taxon_id=args.taxon_id,
        taxon_column=args.taxon_column, project=args.project, project_column=args.project_column,
        catalogue=str(args.catalogue.resolve()) if args.catalogue else None,
        taxon_map_sha256=digest_file(args.taxon_map) if args.taxon_map else None,
        nucleotide_version=args.nucleotide_version, base_url=args.base_url)
    identity['queries'] = source_setting(__file__, 'queries')
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / 'worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = args.output / 'request.json'
        if manifest.exists():
            if not args.resume or json.loads(manifest.read_text()) != identity:
                raise ValueError('Output exists: --resume requires identical input/release/lookup options')
        elif any(p.name != 'worker.lock' for p in args.output.iterdir()):
            raise ValueError('Output directory is not empty and has no matching request manifest')
        write_json(manifest, identity)
        write_json(args.output / 'status.json', dict(updated=now(), status='running', mode=args.mode,
                   input_rows=0, requested_proteins=0, found_proteins=0))
        try:
            return execute(args, fields, protein_column, iterator, identity)
        except Exception as error:
            write_json(args.output / 'status.json', dict(updated=now(), status='failed', mode=args.mode,
                       error_type=type(error).__name__))
            raise


def retrieve_gene(cache, web, release, taxon, native, project):
    token = hashlib.sha256(json.dumps([release, taxon, native]).encode()).hexdigest()
    with (cache.root / 'locks' / ('gene_' + token + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        known_taxa = {taxon} if taxon else cache.gene_taxa(release, native)
        if len(known_taxa) == 1:
            records = cache.get(release, next(iter(known_taxa)), native)
            if records:
                return records, 0
        records = web.retrieve(taxon, native)
        for record in records:
            cache.put(release, record['taxon'], record['scaffold'], record['sequence'],
                      record['length'], [native], record['source'], record['evidence'],
                      aliases=[project] if project else [])
        taxon = records[0]['taxon'] if records else taxon
        found = cache.get(release, taxon, native) if taxon else []
        if not found:
            raise Unresolved('no_scaffold_returned', 'No full scaffold returned by IMG')
        return found, len(records)


def execute(args, fields, protein_column, iterator, identity):
    cache = ScaffoldCache(args.cache)
    bulk = ProjectCache(args.cache, readonly=True) if (args.cache / 'cache.sqlite').is_file() else None
    taxa = Taxa(args, cache, bulk)
    web = ImgWeb(args.base_url, args.cookie_file, args.timeout, args.max_hops,
                 source_setting(__file__, 'queries'), args.request_interval)
    if getattr(args,'http_log',None):
        def observe(event):
            with args.http_log.open('a') as handle:
                handle.write(json.dumps(dict(updated=now(),**event))+'\n')
        web.observer=observe
    try:
        if args.mode == 'ingest':
            write_json(args.output / 'import_receipt.json', ingest(args, cache, web))
        # Most expanded-cluster proteins belong to projects with no local gene
        # index. Gate those misses using the small project tables, avoiding a
        # separate remote-filesystem SQLite lookup for every protein.
        indexed_projects = set()
        if bulk:
            query = "SELECT DISTINCT project_key FROM indexes WHERE status='complete'"
            params = ()
            if args.nucleotide_version:
                query += ' AND nucleotide_version=?'
                params = (args.nucleotide_version,)
            indexed_projects = {r[0] for r in bulk.db.execute(query, params)}
        indexed_aliases = indexed_projects | {alias for alias, project in taxa.bulk_aliases.items() if project in indexed_projects}
        target_genes = set(cache.db.execute('SELECT DISTINCT taxon,gene FROM links WHERE release=?', (args.release,)))
        memo, written, pending = {}, {}, set()
        counts = Counter()
        last = time.monotonic()
        network_block = None
        input_count = output_count = 0
        http_retrieved_scaffolds = 0
        fasta_path = args.output / 'full_contigs.fna'
        mapping_path = args.output / 'protein_to_contig.tsv'
        with fasta_path.with_suffix('.fna.partial').open('w') as fasta, mapping_path.with_suffix('.tsv.partial').open('w') as output:
            writer = csv.DictWriter(output, fieldnames=fields + EXTRA, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for original in iterator:
                input_count += 1
                protein = original[protein_column].strip()
                if not protein:
                    raise ValueError('Empty protein accession at row ' + str(input_count))
                key = (protein, original.get(args.taxon_column), original.get(args.project_column))
                if key not in memo:
                    native, project, taxon = jgi_native(protein), '', None
                    project = original.get(args.project_column, '') if args.project_column else args.project
                    project = project or (jgi_project(protein) if '_' in native and not native.startswith('loc_') else '')
                    records, failure = [], None
                    try:
                        native, project, taxon = taxa.resolve(protein, original)
                    except Unresolved as error:
                        failure = error
                    if taxon and (taxon, native) in target_genes:
                        records = cache.get(args.release, taxon, native)
                    if not records and bulk and (taxon or project or args.project) in indexed_aliases:
                        fallback = bulk_lookup(bulk, protein, taxon or project or args.project, args.nucleotide_version)
                        records = [r['record'] for r in fallback if 'record' in r]
                    if not records and not failure:
                        if args.mode == 'retrieve' and not args.offline:
                            try:
                                if network_block:
                                    raise network_block
                                records, retrieved = retrieve_gene(cache, web, args.release, taxon, native, project)
                                http_retrieved_scaffolds += retrieved
                            except Unresolved as error:
                                failure = error
                                if error.reason in ('browser_auth_required', 'external_redirect', 'network_error', 'service_unavailable'):
                                    network_block = error
                        else:
                            failure = Unresolved('ready_for_workspace_export' if args.mode == 'prepare' else 'not_in_scaffold_cache',
                                                 'Import the generated gene set and export its full scaffolds')
                    if not records and (taxon or native.isdigit()):
                        pending.add((taxon or '', native))
                    packed = []
                    for record in records:
                        seq = record['sequence']
                        seq_sha = hashlib.sha256(seq.upper().encode()).hexdigest()
                        fid = '|'.join((record['project'], record['nucleotide_version'], record['nucleotide_id']))
                        if fid in written and written[fid] != seq_sha:
                            raise ValueError('Conflicting full contigs under one output ID')
                        if fid not in written:
                            fasta.write('>' + fid + ' original_header=' + record['header'] + '\n')
                            for offset in range(0, len(seq), 80):
                                fasta.write(seq[offset:offset+80] + '\n')
                            written[fid] = seq_sha
                        packed.append(dict(img_status='found', img_project=record['project'], img_native_gene=native,
                            img_nucleotide_version=record['nucleotide_version'], img_contig_id=record['nucleotide_id'],
                            img_contig_length=len(seq), img_contig_sha256=seq_sha, img_fasta_record_id=fid,
                            img_source_object=record['cache_object'], img_source_file_id=record['source_file_id'],
                            img_source_object_sha256=record['source_object_sha256']))
                    if not packed:
                        packed = [dict(img_status=failure.reason, img_error=failure.detail,
                                       img_project='IMG_' + taxon if taxon else project, img_native_gene=native)]
                    memo[key] = packed
                    counts[packed[0]['img_status']] += 1
                for packed in memo[key]:
                    writer.writerow(dict(original, **packed))
                    output_count += 1
                if time.monotonic() - last >= args.progress_seconds:
                    status = dict(updated=now(), mode=args.mode, input_rows=input_count,
                                  requested_proteins=len(memo), found_proteins=counts['found'], counts=dict(counts))
                    write_json(args.output / 'status.json', status)
                    print(json.dumps(status), flush=True)
                    last = time.monotonic()
        fasta_path.with_suffix('.fna.partial').replace(fasta_path)
        mapping_path.with_suffix('.tsv.partial').replace(mapping_path)
        batch_dir = args.output / 'workspace_gene_sets'
        batch_dir.mkdir(exist_ok=True)
        for old in batch_dir.glob('batch_*.tsv'):
            old.unlink()
        ordered = sorted(pending)
        batches = []
        for offset in range(0, len(ordered), args.batch_size):
            number = offset // args.batch_size + 1
            file = batch_dir / ('batch_%06d.tsv' % number)
            selected = ordered[offset:offset+args.batch_size]
            file.write_text('gene\timg_genes_%06d\n' % number + ''.join((taxon + ' assembled ' if taxon else '') + gene + '\n' for taxon, gene in selected))
            batches.append(dict(path=str(file), genes=len(selected), sha256=digest_file(file)))
        write_json(args.output / 'workspace_batches.json', batches)
        status = dict(updated=now(), mode=args.mode, status='complete' if counts['found'] == len(memo) else
                      ('prepared_with_unresolved' if args.mode == 'prepare' else 'finished_with_unresolved'),
                      requested_proteins=len(memo), found_proteins=counts['found'], full_contigs=len(written),
                      input_rows=input_count, mapping_rows=output_count, counts=dict(counts),
                      workspace_batches=len(batches), genes_ready_for_workspace_export=len(pending),
                      http_retrieved_scaffolds=http_retrieved_scaffolds,
                      **identity)
        write_json(args.output / 'status.json', status)
        print('IMG proteins found: %d / %d; full contigs: %d; Workspace batches: %d' %
              (counts['found'], len(memo), len(written), len(batches)), flush=True)
        return status
    finally:
        if taxa.gold:
            taxa.gold.close()
        if bulk:
            bulk.db.close()
        cache.db.close()


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--mode', choices=('prepare', 'retrieve', 'ingest'), required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--accessions', type=Path)
    group.add_argument('--blast', type=Path)
    parser.add_argument('--protein-column', default=default_value(__file__, 'protein_column'))
    parser.add_argument('--headerless', action='store_true')
    parser.add_argument('--fields')
    parser.add_argument('--project')
    parser.add_argument('--project-column')
    parser.add_argument('--taxon-id')
    parser.add_argument('--taxon-column')
    parser.add_argument('--taxon-map', type=Path)
    parser.add_argument('--catalogue', type=Path)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--release', required=True, help='Explicit source snapshot label; never mix releases')
    parser.add_argument('--nucleotide-version', help='Optional immutable version for the existing project cache')
    parser.add_argument('--cookie-file', type=Path, help='Private Netscape-format IMG browser-session cookies; not a portal token')
    parser.add_argument('--http-log',type=Path,help='Sanitized per-request timing log; no cookies or session query values')
    parser.add_argument('--base-url', default=source_setting(__file__, 'base_url'))
    parser.add_argument('--timeout', type=float, default=default_value(__file__, 'timeout'))
    parser.add_argument('--max-hops', type=int, default=default_value(__file__, 'max_hops'))
    parser.add_argument('--batch-size', type=int, default=default_value(__file__, 'batch_size'))
    parser.add_argument('--progress-seconds', type=float, default=default_value(__file__, 'progress_seconds'))
    parser.add_argument('--request-interval', type=float, default=default_value(__file__, 'request_interval'))
    parser.add_argument('--offline', action='store_true')
    parser.add_argument('--resume', action='store_true')
    imports = parser.add_mutually_exclusive_group()
    imports.add_argument('--mapping', type=Path)
    imports.add_argument('--gff', type=Path)
    fasta = parser.add_mutually_exclusive_group()
    fasta.add_argument('--fasta', type=Path)
    fasta.add_argument('--fasta-url', help='Ready IMG scaffold-export download URL, followed only within the IMG origin')
    parser.add_argument('--source-url', help='Official export provenance URL for --mode ingest; no credentials')
    args = parser.parse_args()
    if args.project and args.project_column or args.taxon_id and args.taxon_column:
        parser.error('Choose a constant identifier or a per-row column, not both')
    if (args.project_column or args.taxon_column) and not args.blast:
        parser.error('Per-row identifier columns require --blast')
    if args.taxon_id and not args.taxon_id.isdigit():
        parser.error('--taxon-id must be numeric')
    if min(args.timeout, args.max_hops, args.batch_size, args.progress_seconds) <= 0:
        parser.error('Timeouts, hop and batch sizes must be positive')
    if args.request_interval < 0:
        parser.error('--request-interval cannot be negative')
    if any(c.isspace() or c in '|/' for c in args.release):
        parser.error('--release must be an unambiguous label without whitespace, pipes or slashes')
    if args.mode == 'ingest' and (not (args.mapping or args.gff) or not (args.fasta or args.fasta_url) or not args.source_url):
        parser.error('ingest requires --mapping/--gff, --fasta/--fasta-url and --source-url')
    if args.offline and args.fasta_url:
        parser.error('--offline cannot download --fasta-url')
    result = run(args)
    return 0 if args.mode == 'prepare' or result['status'] == 'complete' else 3


if __name__ == '__main__':
    raise SystemExit(main())
