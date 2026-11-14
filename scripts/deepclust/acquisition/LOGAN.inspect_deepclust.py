"""Inspect the complete DeepClust representative annotation table without retaining decompressed data."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import base64
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

import duckdb


COLUMNS = ['cluster_rep', 'cluster_type', 'rep_altern', 'nr_id', 'nr_header',
           'uniprot_id', 'uniprot_header', 'uniprot_keyword']


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--scratch-dir', type=Path, required=True)
    parser.add_argument('--http-headers', type=Path)
    parser.add_argument('--threads',type=int,default=default_value(__file__,'threads'))
    parser.add_argument('--memory-limit',default=default_value(__file__,'memory_limit'))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.scratch_dir.mkdir(parents=True, exist_ok=True)
    summary_path = args.output_dir / 'summary.json'
    if summary_path.exists():
        raise FileExistsError('Summary already exists; choose a fresh output directory')
    started = time.monotonic()
    summary = {'status': 'running', 'input': str(args.input.resolve()),
               'compressed_bytes': args.input.stat().st_size,
               'started_utc': datetime.now(timezone.utc).isoformat(),
               'duckdb_version': duckdb.__version__}

    def save(stage):
        summary['stage'] = stage
        summary['elapsed_seconds'] = time.monotonic() - started
        summary_path.write_text(json.dumps(summary, indent=2) + '\n')
        print(stage, flush=True)

    save('verify_checksums')
    sha = hashlib.sha256()
    md5 = hashlib.md5()
    with args.input.open('rb') as stream:
        while chunk := stream.read(8 << 20):
            sha.update(chunk)
            md5.update(chunk)
    summary.update(sha256=sha.hexdigest(), md5=md5.hexdigest())
    if args.http_headers:
        headers = {}
        for line in args.http_headers.read_text().splitlines():
            if ':' in line:
                key, value = line.split(':', 1)
                headers[key.lower()] = value.strip()
        summary['http_headers'] = headers
        assert int(headers['content-length']) == summary['compressed_bytes']
        expected = headers.get('x-amz-meta-md5chksum')
        if expected:
            summary['server_md5'] = base64.b64decode(expected).hex()
            assert summary['server_md5'] == summary['md5'], 'Server MD5 mismatch'
            summary['server_md5_verified'] = True
    save('verify_gzip_integrity')
    subprocess.run([shutil.which('pigz') or 'gzip', '-t', str(args.input)], check=True)
    summary['gzip_integrity_verified'] = True
    save('load_strict_eight_column_TSV')
    with tempfile.TemporaryDirectory(prefix='deepclust-inspection.', dir=args.scratch_dir) as work:
        con = duckdb.connect(str(Path(work) / 'inspection.duckdb'))
        try:
            con.execute('SET memory_limit = ?', [args.memory_limit])
            con.execute('SET threads = ?', [args.threads])
            con.execute('SET preserve_insertion_order = false')
            con.execute('SET temp_directory = ?', [str(Path(work) / 'spill')])
            con.execute("CREATE TABLE records AS SELECT * FROM read_csv(?, delim='\t', header=true, all_varchar=true, quote='', escape='', nullstr=['NA',''], strict_mode=true, parallel=false, max_line_size=16777216)", [str(args.input)])
            actual = [row[0] for row in con.execute('DESCRIBE records').fetchall()]
            assert actual == COLUMNS, actual
            count = con.execute('SELECT count(*) FROM records').fetchone()[0]
            summary['rows'] = count
            summary['columns'] = COLUMNS

            def query(sql):
                result = con.execute(sql)
                names = [d[0] for d in result.description]
                return [dict(zip(names, row)) for row in result.fetchall()]

            def table(name, sql):
                rows = query(sql)
                import csv
                with (args.output_dir / (name + '.tsv')).open('w', newline='') as stream:
                    if rows:
                        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
                        writer.writeheader()
                        writer.writerows(rows)
                return rows

            save('column_profiles_and_exact_identifier_counts')
            profiles = []
            distinct = {}
            for name in COLUMNS:
                row = query(f'SELECT count(*) FILTER (WHERE "{name}" IS NULL) AS missing, min(length("{name}")) AS min_characters, max(length("{name}")) AS max_characters, avg(length("{name}")) AS mean_characters FROM records')[0]
                row = dict(column=name, **row)
                if name in ('cluster_rep', 'rep_altern', 'nr_id', 'uniprot_id', 'cluster_type'):
                    row['distinct_nonmissing'] = con.execute(f'SELECT count(DISTINCT "{name}") FROM records').fetchone()[0]
                    distinct[name] = row['distinct_nonmissing']
                profiles.append(row)
                print(name, row, flush=True)
            summary['column_profiles'] = profiles
            summary['distinct_identifiers'] = distinct
            summary['repeated_cluster_rep_rows'] = count - profiles[0]['missing'] - distinct['cluster_rep']
            if summary['repeated_cluster_rep_rows'] == 0 and profiles[0]['missing'] == 0:
                summary['exact_duplicate_rows'] = 0
            else:
                summary['exact_duplicate_rows'] = count - con.execute('SELECT count(*) FROM (SELECT DISTINCT * FROM records)').fetchone()[0]
            save('annotation_coverage_and_cluster_categories')
            summary['cluster_types'] = table('cluster_types', 'SELECT cluster_type, count(*) AS rows FROM records GROUP BY cluster_type ORDER BY rows DESC')
            summary['annotation_coverage'] = table('annotation_coverage', "SELECT CASE WHEN nr_id IS NOT NULL AND uniprot_id IS NOT NULL THEN 'NR_and_UniProt' WHEN nr_id IS NOT NULL THEN 'NR_only' WHEN uniprot_id IS NOT NULL THEN 'UniProt_only' ELSE 'neither' END AS coverage, count(*) AS rows FROM records GROUP BY coverage ORDER BY rows DESC")
            summary['representative_sources'] = table('representative_sources', "SELECT CASE WHEN starts_with(cluster_rep,'MGV-GENOME-') THEN 'MGV' WHEN contains(cluster_rep,'_') THEN split_part(cluster_rep, '_', 1) ELSE 'unclassified_identifier' END AS source_prefix, count(*) AS rows FROM records GROUP BY source_prefix ORDER BY rows DESC")
            summary['alternate_sources'] = table('alternate_sources', "SELECT split_part(rep_altern, '_', 1) AS source_prefix, count(*) AS rows FROM records GROUP BY source_prefix ORDER BY rows DESC")
            summary['mapping_checks'] = query("SELECT count(*) FILTER (WHERE cluster_rep = rep_altern) AS original_equals_alternate, count(*) FILTER (WHERE rep_altern = 'NR_' || nr_id) AS alternate_equals_NR_accession, count(*) FILTER (WHERE nr_id IS NOT NULL AND nr_header IS NULL) AS nr_id_without_header, count(*) FILTER (WHERE uniprot_id IS NOT NULL AND uniprot_header IS NULL) AS uniprot_id_without_header, count(*) FILTER (WHERE regexp_matches(nr_id, '[;,|\\s]')) AS multi_token_nr_ids, count(*) FILTER (WHERE regexp_matches(uniprot_id, '[;,|\\s]')) AS multi_token_uniprot_ids FROM records")[0]
            table('nr_accession_prefixes', "SELECT CASE WHEN starts_with(nr_id,'WP_') THEN 'WP_' WHEN regexp_matches(nr_id, '^[A-Z]+[0-9]') THEN regexp_extract(nr_id, '^([A-Z]+)', 1) ELSE 'other' END AS accession_prefix, count(*) AS rows FROM records WHERE nr_id IS NOT NULL GROUP BY accession_prefix ORDER BY rows DESC")
            save('annotation_examples_and_top_terms')
            table('organism_labels_top50', "SELECT regexp_extract(nr_header, '\\[([^\\[\\]]+)\\]$', 1) AS final_bracket_label, count(*) AS rows FROM records WHERE nr_header IS NOT NULL GROUP BY final_bracket_label HAVING final_bracket_label <> '' ORDER BY rows DESC LIMIT 50")
            summary['annotation_flags'] = query("SELECT count(*) FILTER (WHERE contains(lower(nr_header), 'hypothetical protein')) AS nr_hypothetical_protein_rows, count(*) FILTER (WHERE contains(lower(uniprot_header), 'uncharacterized protein')) AS uniprot_uncharacterized_protein_rows FROM records")[0]
            table('uniprot_keywords_top100', "SELECT keyword, count(*) AS rows FROM (SELECT unnest(list_distinct(list_transform(string_split(regexp_replace(uniprot_keyword, '\\{[^}]*\\}', '', 'g'), ';'), lambda x: trim(x)))) AS keyword FROM records WHERE uniprot_keyword IS NOT NULL) WHERE keyword <> '' GROUP BY keyword ORDER BY rows DESC LIMIT 100")
            table('repeated_cluster_representatives_examples', 'SELECT cluster_rep, count(*) AS rows FROM records GROUP BY cluster_rep HAVING count(*)>1 ORDER BY rows DESC, cluster_rep LIMIT 20')
            table('repeated_nr_ids_examples', 'SELECT nr_id, count(*) AS rows FROM records WHERE nr_id IS NOT NULL GROUP BY nr_id HAVING count(*)>1 ORDER BY rows DESC, nr_id LIMIT 20')
            examples = []
            for condition in ['nr_id IS NOT NULL AND uniprot_id IS NULL', 'nr_id IS NULL AND uniprot_id IS NOT NULL', 'nr_id IS NOT NULL AND uniprot_id IS NOT NULL', 'cluster_rep <> rep_altern']:
                examples.extend(query('SELECT * FROM records WHERE ' + condition + ' LIMIT 3'))
            (args.output_dir / 'example_rows.json').write_text(json.dumps(examples, indent=2) + '\n')
            summary['interpretation_limits'] = ['No amino-acid sequence column.', 'No complete list of cluster members.', 'Cluster size is categorical; no exact member count column.', 'No sequence identity or alignment column.', 'Representative and alternate-representative roles are inferred from column names and observed identifier relationships.', 'Organism summaries extract final bracketed NR header labels; they are not taxonomic reconciliation.']
            summary['status'] = 'complete'
            summary['completed_utc'] = datetime.now(timezone.utc).isoformat()
            save('complete')
        finally:
            con.close()


if __name__ == '__main__':
    main()
