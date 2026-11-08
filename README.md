# DeepClust protein search and full-contig retrieval

Reusable tools for installing the DeepClust data, searching protein representatives,
expanding complete clusters, and recovering the **original full nucleotide contigs**
behind protein accessions. Original BLAST columns, protein sequences, duplicates,
one-to-many mappings, source versions and unresolved reasons are preserved.

This repository contains software, tests, source-specific procedures and a dated
project report. Multi-terabyte sequence databases, provider credentials and live
cache contents are external inputs.

## Start here

- [Installation and workflow](docs/workflow.md)
- [Provider capabilities and limitations](docs/providers.md)
- [Persistent caches, authentication and recovery](docs/cache-and-recovery.md)
- [Script cleanup review](docs/script-review.json)
- [Latest full project report, revision 7 (PDF)](reports/deepclust_project_report_20261107_v7.pdf)
- [Report source](reports/deepclust_project_report_20261107_v7.md) · [Validation](reports/deepclust_project_report_20261107_v7.validation.json)
- [Preserved previous edition, revision 6 (14 pages)](reports/deepclust_project_report_20261107_v6.pdf)
- [Full installed database source counts](reports/deepclust_all_source_counts_20261107.tsv)
- [IMG projects ranked by hit-set protein count](reports/img_projects_ranked_by_hits_20261107.tsv)
- [Detailed procedures for each database](skills/deepclust-retrieval/references/databases.md)

## Setup

Python 3.11 is the tested interpreter. Install the recorded Python dependencies:

```bash
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

External programs depend on the operation: DIAMOND with BLAST database support,
NCBI BLAST+ (`makeblastdb`, `blastdbcmd`, `tblastn`), SGE `qsub`, `zstd`, GNU
`sort`, and optionally a C++17 compiler plus OpenSSL development headers for the
streaming FASTA/hash tools. Tests use synthetic fixtures and mocked provider
responses. They do not run production searches or download provider databases.

All job inputs, accessions, machine paths and credential-file paths are explicit
CLI arguments or external configuration. Runtime settings and pinned provider
releases are in `scripts/deepclust/runtime_defaults.json` and `source_releases.json`.
Existing tools accept `--defaults-file` and `--sources-file` overrides. Start with
each command's `--help`; dated investigation notes can show earlier interfaces.

## Main entry points

| Task | Entry point |
|---|---|
| Download and verify the complete published DeepClust inventory | `download_deepclust.py` |
| Search existing BLAST volumes as separate SGE jobs and merge | `search_diamond_shards.py` |
| Expand all members of hit clusters | `scripts/deepclust/LOGAN.expand_diamond_hit_clusters.py` |
| Split expanded hits by original source | `scripts/deepclust/prepare_nucleotide_jobs.py` |
| Retrieve source nucleotide records | Source-specific `retrieve_*` and provider helpers |
| Preserve original BLAST rows with nucleotide sequences/reasons | `scripts/deepclust/export_nucleotide_hit_rows.py` |
| Acquire IMG projects in ranked batches | `scripts/deepclust/acquire_ranked_img_projects.py` |
| Extract IMG full contigs from the persistent cache | `scripts/deepclust/img_cached_contigs.py` |
| Search all cached IMG/GOLD project metadata | `scripts/deepclust/search_img_metadata.py` |
| Count sources over the full DeepClust accession column | `scripts/deepclust/count_deepclust_sources.py` |

## Measured coverage

The complete installed protein Parquet was scanned on 2026-11-07:
**19,388,011,922 identifier rows**, 116,210 row groups, 12 retained source groups.
These are identifier-row counts after preprocessing, not distinct amino-acid
sequence counts or the original publication's input totals. No separate SMAGs
prefix was found; absence of that label does not prove absence of its sequences.
The report contains the complete per-source table and the exact caveats.

The source counts cover the entire installed database. Nucleotide retrieval
counts in the report cover one example BLAST and are explicitly dated. An index
or wrapper's existence does not mean all proteins from a source are resolvable.

## Development and maintenance

Keep provider procedures in separate `skills/deepclust-*/references/memo.md`
files. Record exact releases, official identifier relationships, checksums,
timings, failures and limitations. Credentials belong in private external files.
Update documentation and meaningful regression tests when behavior changes.
See [AGENTS.md](AGENTS.md) for the project contract.
