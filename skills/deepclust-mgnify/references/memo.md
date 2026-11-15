# MGnify: current retrieval procedure

## First rule: user decisions and database storage

The user explicitly requires: **Never decide anything without asking. Never guess.**
Follow choices already authorized; ask before any unspecified choice or change.
**Never create, build, stage, copy or benchmark a database in `/tmp` or another
system temporary directory.** A database is not temporary because it is being
built or tested. Use the explicitly configured VAST location. Ask before choosing
any other non-temporary location. This applies to database files and indexes of
any size. Configure database-test temporary paths explicitly on VAST as well.
Do not use a local-scratch database for a VAST performance comparison.

## Batch-first requirement

Implement and validate for thousands of proteins/scaffolds, not just individual
examples. Group requests by provider and assembly, deduplicate scaffold retrieval,
reuse persistent caches, bound concurrency and preserve per-item progress/errors.
Follow the shared batch-first contract and measure end-to-end batch performance.


## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Reviewed 2026-11-09. The pinned 2026_07 full occurrence metadata download and
all-target scan are complete. Earlier download-speed checkpoints and representative
API coverage are not the current retrieval status. Current production unresolved
cases are release-membership misses, not ongoing processed-assembly errors.

Cache: `${MGNIFY_CACHE}`.
Implementations: `scripts/deepclust/providers/mgnify/mgnify_bulk_mapping.py` and
`retrieve_mgnify_contigs.py` in the canonical repository. Supply explicit run root,
cache, output and worker settings; use external runtime/release configuration.

## Exact release mapping and complete contigs

Use official release occurrences, not only the representative protein API.
A protein API 404 does not establish accession absence. Scan all row groups for
the requested MGYP IDs and preserve every occurrence and original BLAST column.
Map occurrence ERZ assembly to MGYA analysis and exact contig name. Pipeline v5
supports the contig endpoint; v4.1 requires the downloadable FASTA labelled
`Processed contigs`. Cache and byte-index each processed assembly once, then
extract the entire source record, never only gene coordinates.

The Parquet source is
https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/mgy_proteins_metadata.parquet
The user authorized removing the local original. Its 19 column names and pinned
reacquisition URL are documented in `docs/mgnify-database-structure.md`. Keep
source identities and the download journal as provenance; reacquire the pinned
release if required.
The downloader journals fsynced range hashes, ETag/Last-Modified and exact
Content-Range. Sparse apparent file size is not download progress. Resume only
committed ranges from the same source. A partial scan cannot establish absence.
Selected runtime concurrency can be adjusted through the external transfer
control file; do not reset the journal to change throughput.

Use typed failures for transport, invalid response bodies, unavailable original
assemblies and absent source metadata. Check that a successful HTTP body is actual
FASTA. A partially recovered protein remains partial until all selected official
occurrences finish; re-export complete merged outputs after repairs.
Retry/merge and concurrency details: [error recovery](error-recovery.md).

## Historical metadata misses

The completed current occurrence and all-protein-ID scans independently establish
absence from this pinned release for the remaining input set; they do not establish
why each historical ID disappeared. A complete 2019_05 assembly-table scan restores
some exact MGYP-to-ERZ relationships, but assembly identity alone is not a contig.
All four 2019_05 header archives are downloaded and their complete exact-ID scans
finished. Matching headers are available; production integration and exact parent
resolution remain separate from metadata recovery. An earlier five-protein preview
is not a validated production export.
The 2019 assembly list uses commas rather than the newer semicolon schema; make
this separator explicit and validate every ERZ while retaining multiple parents.
Detailed counts, source fingerprints and limitations:
[metadata miss investigation](metadata-misses.md) and consolidated evidence.

`index_mgnify_legacy_headers.py` ingests exact-ID scan matches only after complete
archive, requested-ID fingerprint, source identity, byte count and matched-row
receipts agree. Supply `--scan-complete`, `--matches`, `--ids`,
`--archive-complete` and `--cache`. An index for selected IDs is not a global index.
`index_mgnify_cached_assemblies.py` inventories existing assemblies and byte indexes
using receipts; this is not new whole-cache checksum validation.

`recover_mgnify_legacy_cached.py` requires explicit `--config`, `--proteins`,
`--index-cache`, `--assembly-manifest` and `--output`. It joins exact identifiers
or a unique configured delimiter-qualified prefix, rejects ambiguous aliases and
out-of-bounds coordinates, and exports full contigs plus diagnostics. It does not
guess by ordinal or use protein similarity. Isolated recovery outputs do not
modify production counts. Translation is skipped unless the user expressly
requests `--validate-translation`; an assumed universal genetic code is invalid.

Parallel cache metadata/JSON updates use per-project locking. Do not remove locks
or recreate shared metadata to work around a concurrent startup failure.
Docs: https://docs.mgnify.org/src/docs/mgnify-proteins-contig-sequences.html
https://docs.mgnify.org/src/docs/mgnify-proteins-parquet-queries.html

## Evidence and maintenance

For a cleaned shared-search subset, use `analyze_shared_retrieval_gaps.py` with
the compressed shared-hit audit, complete historical-header scan receipts and
saved processed-assembly inventory. Separate absent historical IDs, uncached
assemblies, incompatible contig namespaces, and validated cached full records.
The configured hyphen-delimited original-ID extension must have a unique match;
do not replace it with ordinal matching. Count proteins with at least one parent
separately from those with every known historical occurrence matched. The latest
analysis read and validated complete cached DNA without translation; these
candidates are not yet merged production recoveries. Counts and source fingerprints
are in `Shared_search_first_three_gap_analysis_20261112` and the canonical report.

Current counts, dated provider failures and result fingerprints belong in the
single `data/project-evidence.json` and `docs/project-report.md`, rather than in
appended progress logs here. Preserve historical receipts; replace obsolete
operational instructions when policy or implementation changes.
Use explicit input, cache, output and executable paths. Runtime and source-release
settings live in external configuration. Never store tokens in documentation.
Canonical workflow: https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/workflow.md


## ID-only external entry point

The repository-root `retrieve_nucleotides.py` prepares provider tasks from IDs,
optionally prepares pinned occurrence metadata, and runs the current MGnify
adapter with `--accessions-only`. It reuses a persistent metadata/assembly cache
and exports complete records with unresolved occurrences preserved. Missing
supplied AA no longer causes a false sequence-mismatch error; callers providing
AA still retain that check. This does not integrate historical recovery outputs
or establish all-release completeness. No translation is performed.


## Storage planning requirement

Before large transfers, extraction or indexes, apply the shared batch contract's
Storage review before large operations. Reuse permanent sources and existing
indexes, estimate retained and peak temporary bytes, prefer streaming, and avoid
copying metadata fields or full sequence files merely for lookup convenience.
Capture planned versus actual storage in the run receipt and consolidated evidence.


## Global protein-ID lookup without duplicated metadata

Use `mgnify_global_index.py` and `config/mgnify-global-index.example.json` to index
all source protein IDs, not only previously requested/cached IDs. The single
packed integer column encodes numeric protein ID and metadata row-group number.
Distinct protein/block pairs retain all occurrences through the original Parquet.
This block-locator format does not copy scaffold fields. Its scattered-batch
lookups can require decoding most of the source and do not establish fast retrieval. Source block
offsets already exist in the Parquet footer; sampled blocks lack page indexes.
`GlobalIndex.lookup` groups reads by source block and returns its full metadata
rows. A completed, matching source/index receipt is mandatory. The root entry
point's mapping-only MGnify settings accept `global_index`, `metadata_parquet` and
a bounded `mapping_batch_size`; the reader is reused throughout the provider run.
Measure complete metadata retrieval time as well as index search speed.


Use `benchmark_mgnify_index.py --config CONFIG` with
`config/mgnify-index-benchmark.example.json` after publication, or while the
builder holds its lock. The benchmark waits for a completed matching receipt,
then measures opening and repeated end-to-end metadata lookups for configured
batch sizes. It samples IDs across source blocks, verifies every returned row
and sampled source occurrence, and checks a known out-of-range ID. Report index
size and process peak RSS. First-pass timings are not controlled cold-cache
measurements; OS/NFS caches are not flushed. This validation does not independently
rescan the entire release for omitted occurrences. It writes one small report,
without copying source metadata or creating files per protein.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.


## Scaffold identities and sequence routing

Use the requested two-table SQLite format for the normalized mapping index:
`scaffolds(contig_id PRIMARY KEY, contig_name, contig_length, assembly_accession,
pipeline_version)` and `links(protein_id, contig_id, PRIMARY KEY(protein_id,
contig_id)) WITHOUT ROWID`. Collapse identical pairs while retaining every
distinct contig per protein. Preserve the first source scaffold description and
assembly; do not silently merge or select other assemblies.

`mgnify_sqlite_index.py --config CONFIG` streams the existing sorted Parquet
intermediates through the native importer. Build in the configured VAST directory;
use the shared cache only for the closed, checksum-verified immutable database.
Validate all link targets, input/output counts, SQLite quick_check, source
identity, sample mappings and batch timings before publication. Delete the
explicitly authorized two derived Parquet inputs after validation. The user also
authorized removing the local original occurrence Parquet after its column names
and pinned reacquisition URL were documented in `docs/mgnify-database-structure.md`.
Keep its source identity, download provenance and retirement receipt; reacquire
the pinned release if occurrence coordinates, environment annotations or other
fields absent from SQLite are requested. Do not treat the old download-completion
receipt as proof that a retired data file still exists.
Failed validation must never publish a completion receipt or
retire the source tables. A partially loaded database is not resumable by this
importer. Monitor real size; SQLite can be larger than compressed Parquet.

Use `SQLiteIndex.lookup` and `scaffold_plan` for batches. Main metadata settings
accept `sqlite_index` and `sqlite_cache_kib`. Readers must use read-only immutable
mode after completion; do not mutate a database used by immutable readers. The
index contains no nucleotide sequences and does not audit all source assembly
occurrences. Record full-release benchmarks separately from pilot measurements.
See `docs/mgnify-database-structure.md` for schema, cache roles and checks.

## Assembly-to-SRA correspondence

Restrict ERZ-to-run exports to the ERZ values observed in the specified local
MGnify occurrence release. Do not substitute the live catalogue's membership.
Project only `assembly_accession` to establish the distinct input set, without
an occurrence-wide external sort. Preserve one-to-many explicit run relations
from MGnify assembly metadata or ENA analysis `run_accession`. Missing explicit
links can be supplemented by an exact `Genome assembly: RUN` title and matching
`webin-genome-RUN` alias only when the named public run has the same sample;
label that evidence separately. A coassembly's explicit run links need not all
share the assembly's sample. Never infer all source runs from sample membership.
Keep unresolved ERZs visible, save shared compressed response archives rather
than per-assembly files, and verify output membership against the complete input
set. The correspondence table and its receipts belong in the common MGnify cache.

An ERZ with a larger number is not necessarily a replacement for a smaller one.
The inspected duplicate-contig examples were public assemblies from different
samples. Status and replacement claims require provider evidence; do not discard
an assembly association based on accession order alone.

## Full SRC–MGnify SRA-run comparison

For a full database comparison, use all SRC accession rows from the completed
DeepClust accession/cluster index and the release-restricted MGnify ERZ-to-SRA
mapping. Do not use a search-hit subset or infer runs for unresolved assemblies.
The one-time analysis is `scripts/deepclust/audit/compare_src_mgnify_runs.py`;
all input paths, validation totals and resources come from its external config.
Completed results, checksums and exact settings are consolidated in
`SRC_MGnify_full_SRA_run_comparison` in `data/project-evidence.json`. The separate
`reports/src-mgnify-sra-comparison.pdf` explains the comparison, and
`data/src-mgnify-sra-runs.tsv.gz` contains every run and assembly association.
“Only” refers to these pinned resolved lists, not global biological absence.
