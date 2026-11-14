# MGnify: current retrieval procedure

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

The user authorized a normalized two-table index: `(protein_id, contig_id)` links
and scaffold rows with `contig_id`, `contig_name`, `contig_length`,
`assembly_accession` and `pipeline_version`. Use `mgnify_scaffold_index.py` and
explicit configuration. `ScaffoldIndex.lookup` batches both key lookups without
rereading source metadata. `scaffold_plan` groups by assembly/pipeline and
consolidates scaffold downloads while preserving all associated proteins.

Build the unique scaffold table before the protein-link table. First check
scaffold attributes and all alternative descriptions per numeric ID. Log missing
or blank names/assemblies, missing or nonpositive lengths, and missing or
nonfinite pipeline versions without rejecting the selected scaffold. Use one
`scaffold_attribute_problems.jsonl` with typed invalid-attribute and conflict
events. Footer checks alone do not establish absence of conflicting descriptions.

For conflicting descriptions of one scaffold ID, the user requires continuing:
select the most frequent complete description, break ties by fixed lexical order,
and log every conflict, alternative count and choice to one JSONL file. Do not
stop merely because a description conflicts. Keep selected missing-route fields
visible; do not invent them. Reuse validated completed build stages on restart.

The metadata-only root entry point accepts `providers.mgnify.scaffold_index`.
The index contains no nucleotide sequences. Existing sequence routes remain
separate; mapping throughput does not prove download throughput. See the repository
`docs/mgnify-database-structure.md` for the complete schema, batch data flow,
sequence locations, cache roles, conflict policy and validation limits.
