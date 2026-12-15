# DeepClust protein search and full-contig retrieval

Machine-specific locations and server names belong in a local site
configuration. An existing configuration on cbbdev12 is available at
`/home/tolstoy/DEEPCLUST.dir/github/deepclust-discussions/config/site.json`.
It is readable by users on cbbdev12; separate access to the referenced databases
and tools is required. Use your own writable workspace and adjust user-specific
paths in your own configuration. See the [configuration README](config/README.md)
and [site setup instructions](docs/site-configuration.md). Configuration values
and credentials are excluded from the public repository.

Reusable tools for installing the DeepClust data, searching protein representatives,
expanding complete clusters, and recovering the **original full nucleotide contigs**
behind protein accessions. Original BLAST columns, protein sequences, duplicates,
one-to-many mappings, source versions and unresolved reasons are preserved.

This repository contains software, tests, source-specific procedures and a dated
project report. Multi-terabyte sequence databases, provider credentials and live
cache contents are external inputs.

## Start here

- **[New user quickstart: Codex, installation, skills and your first retrieval](docs/getting-started.md)**
- [Inside NCBI: cbbdev12 and installed DeepClust database paths](docs/getting-started.md#case-1-inside-the-ncbi-perimeter--cbbdev12-and-existing-databases) · [Outside NCBI](docs/getting-started.md#case-2-outside-the-ncbi-perimeter--connect-through-the-ncbi-gateway)
- [Already installed Codex? Ask it to set up and use this repository](docs/getting-started.md#let-codex-perform-the-setup)
- [Without Codex: search a protein FASTA against representatives on the farm](docs/search-representatives.md)
- [Search representative clusters and retrieve proteins and source DNA](docs/representative-search-comparison.md)
- [Worked use case: finding long homologs from five divergent proteins](docs/five-protein-homology-search.md)
- [SRA STAT taxonomic profiles for LOGAN hit runs](docs/sra-stat-logan-hit-profiles.md)
- [COG workflows: membership, trees and gene neighborhoods](docs/cog-mcp.md)
- [BFVD v3: protein sequences, A20 hashes and clusters](docs/bfvd-v3.md)
- [Check UniProt accession status in batches](docs/uniprot-accession-status.md)
- [Installation and workflow](docs/workflow.md)
- [Map IMG protein IDs with the installed JGI Parquet export](docs/img-local-metadata.md)
- [IMG batch mapping, online fallback and full-scaffold retrieval](docs/img-scaffold-retrieval.md)
- [Provider capabilities and limitations](docs/providers.md)
- [Additional sequence databases and GOPC access](docs/additional-sequence-databases.md)
- [Persistent caches, authentication and recovery](docs/cache-and-recovery.md)
- [Globus: JGI staging, transfers and cache integration](docs/globus-jgi.md)
- [Code directories and helper inventory](docs/code-layout.md)
- [Script cleanup review](docs/script-review.json)
- [Report directory and topic PDFs](reports/project_report.pdf)
- [IMG retrieval tests and validation](reports/img-retrieval-validation.pdf) — test explanations, complete inventory and live checks.
- [Full SRC–MGnify SRA run comparison](reports/src-mgnify-sra-comparison.pdf) — complete run lists, overlap, mapping coverage and reproducibility; [all run memberships](data/src-mgnify-sra-runs.tsv.gz).
- [I. unifasciatus EVE: all-hit tree, alignment and full protein FASTA](alignments/I_unifasciatus_EVE_full_pairwise/README.md)
- [S. fiordicum EVE: results and recursive file guide](docs/S_fiordicum_EVE_results.md) · [Scientific report PDF](reports/S_fiordicum_EVE_report.pdf)
- [Editable report source](docs/project-report.md) · [Supporting evidence and validation](data/project-evidence.json)
- [Detailed procedures for each database](skills/deepclust-retrieval/references/databases.md)

## Requested search scope

The downstream search is **TBLASTN against full nucleotide contigs**. Preserve
source files and full-contig exports. Process the supplied protein accessions and
ask the user before unspecified choices, assumptions or scope changes.

## Setup

Use your own writable checkout and allocated VAST workspace. The installed
DeepClust databases are read-only inputs. Put your
environment, skill links, configs, results, logs and writable caches in your
own directories; see the [workspace instructions](docs/getting-started.md#manual-alternative).

Python 3.11 is the tested interpreter. Install the recorded Python dependencies:

```bash
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

Set `DEEPCLUST_TEST_TMP_ROOT` to an existing writable directory on your VAST allocation. The suite creates temporary fixture databases there. NumPy, SciPy, Matplotlib, and NetworkX are included in the project requirements for plotting and graph tests.

```bash
TMPDIR="${DEEPCLUST_TEST_TMP_ROOT:?set a VAST fixture directory}" \
  DEEPCLUST_TEST_TMP_ROOT="$DEEPCLUST_TEST_TMP_ROOT" \
  .venv/bin/python -m unittest discover -s tests -v
```

External programs depend on the operation: DIAMOND with BLAST database support,
NCBI BLAST+ (`makeblastdb`, `blastdbcmd`, `tblastn`), SGE `qsub`, `zstd`, GNU
`sort`, and optionally a C++17 compiler plus OpenSSL development headers for the
streaming FASTA/hash tools. Tests use synthetic fixtures and mocked provider
responses. They do not run production searches or download provider databases.

All job inputs, accessions, machine paths and credential-file paths are explicit
CLI arguments or external configuration. Runtime settings and pinned provider
releases are in `scripts/deepclust/runtime_defaults.json` and `source_releases.json`.
Provider helpers accept `--defaults-file` and `--sources-file` overrides; job drivers use explicit `--config` files where documented. Start with
each command's `--help`; dated investigation notes can show earlier interfaces.

## Main entry points

For a list of protein IDs, use the single entry point below. Copy and edit
[`config/protein-id-retrieval.example.json`](config/protein-id-retrieval.example.json)
with your contact email and provider/cache configuration first. NR explicitly selects
`public_then_internal` with an internal configuration, or `public_only` when internal
access is unavailable:

```bash
python scripts/deepclust/retrieval/retrieve_nucleotides.py --input /path/to/proteins.txt \
  --output /path/to/results --cache /path/to/shared-cache \
  --config /path/to/retrieval.json
```

Input is one protein ID per line. Outputs are `protein_to_nucleotide.tsv`,
`nucleotides.fna`, `unresolved.tsv` and `report.json`. Independent providers can
run in parallel. Add `--plan` to inspect commands without downloading or creating
files. See [configuration, provider coverage and cache reuse](docs/workflow.md#protein-ids-to-nucleotide-fasta-in-one-command).

| Task | Entry point |
|---|---|
| Protein ID list → nucleotide ID mappings and combined nucleotide FASTA | `scripts/deepclust/retrieval/retrieve_nucleotides.py` |
| Authorized SRC/MERC searches against same-run LOGAN contigs | `scripts/deepclust/providers/logan/search_logan_proteins.py plan/run --config FILE`; shared run databases, parallel workers and combined candidate outputs |
| Assemble nucleotide candidates from raw reads using protein targets | `scripts/deepclust/search/assemble_sra_protein.py --protein-fasta FILE --sra-accession RUN --genetic-code CODE --config FILE --output DIR`; [SAUTE procedure](docs/workflow.md#protein-guided-assembly-from-raw-sra-reads) |
| Download and verify the complete published DeepClust inventory | `scripts/deepclust/acquisition/download_deepclust.py` |
| Search existing BLAST volumes as separate SGE jobs and merge | `scripts/deepclust/search/search_diamond_shards.py` |
| Cluster every protein in a FASTA using MPI DIAMOND-DeepClust | [`mpi_deepclust.py`](scripts/deepclust/search/mpi_deepclust.py); [usage guide](docs/mpi-deepclust.md) |
| Run MPI HHpred, HHblits, HMMER or PSI-BLAST | [MPI sequence search guide](docs/mpi-search-tools.md) |
| Expand all members of hit clusters | `scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py` |
| Split expanded hits by original source | `scripts/deepclust/retrieval/prepare_nucleotide_jobs.py` |
| Retrieve source nucleotide records | Source-specific `retrieve_*` and provider helpers |
| Launch prepared provider jobs using current IMG/NR routes | `scripts/deepclust/retrieval/launch_nucleotide_jobs.py` with explicit `--img-config`, `--nr-config` and `--mgnify-cache` where required; [configuration and dry run](docs/workflow.md#retrieve-complete-source-contigs) |
| Preserve original BLAST rows with nucleotide sequences/reasons | `scripts/deepclust/retrieval/export_nucleotide_hit_rows.py` |
| Batch-map IMG proteins without cart changes | `scripts/deepclust/providers/img/map_img_requested_proteins.py` ([guide](docs/img-scaffold-retrieval.md)) |
| Acquire IMG projects in ranked batches | `scripts/deepclust/providers/img/acquire_ranked_img_projects.py` |
| Extract IMG full contigs from the persistent cache | `scripts/deepclust/providers/img/img_cached_contigs.py` |
| Search all cached IMG/GOLD project metadata | `scripts/deepclust/providers/img/search_img_metadata.py` |
| Search authorized proteins against a cached source assembly | `scripts/deepclust/search/assembly_tblastn.py` and `assembly_tblastn_batch.py` |
| Count sources over the full DeepClust accession column | `scripts/deepclust/indexing/count_deepclust_sources.py` |

DIAMOND submissions always append `qlen`, `slen`, `qcovhsp` and `scovhsp` to
the standard twelve BLAST columns. Every hit remains subject to the original
search settings; no coverage filter is introduced. A run produces headerless
`diamond.tsv`, labeled `diamond.with_headers.tsv`, and coverage statistics in
its verified `summary.json`. The workspace runner links to this canonical script.
For cluster expansion of the extended report, supply
`--hits-manifest /absolute/run/manifest.json` so all declared hit fields survive.
Coverage fields continue to describe the searched representative HSP when rows
are expanded to members.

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

### Rebuild the PDF directory

Edit `docs/project-report.md` as the canonical source and maintain statistics in
`data/project-evidence.json`. The section map is
`config/project-report-sections.json`. Build the master directory and all topic
PDFs together; do not overwrite the master with the single-document renderer.

```bash
.venv/bin/python tools/build_project_report.py \
  --source docs/project-report.md \
  --config config/project-report-sections.json \
  --output-dir reports \
  --renderer tools/render_project_report.py \
  --font-dir /usr/share/fonts/dejavu \
  --pdfinfo /usr/bin/pdfinfo
```

### Documentation conventions

Keep guides, memos and PDFs reusable. Scheduler/PID values, temporary run paths,
personal receiver IDs and live status belong in run receipts and consolidated
evidence, not procedure text. Use configured path roles described in
[cache and execution conventions](docs/cache-and-recovery.md#configured-paths-and-execution-records).
Preserve scientific accessions, release versions, checksums and completed results.
