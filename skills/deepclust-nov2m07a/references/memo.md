# NOV2M07A: procedure and investigation memo

## Explicit actions; no silent changes

The user explicitly requires: **“nothing silent - everything should be explicit.”**
Before acting, state the concrete change, affected files/data/paths and reason.
Use authorization already given; ask before an unspecified choice or any new
proposal, scope, method, parameter, storage location, deletion or fallback.
Announcing a proposal is not approval. Pass inputs, cache/output paths and
settings explicitly; if required configuration is missing, report it rather
than silently selecting a location or behavior. Explain failures and any change
in approach. Afterward, report what actually changed, the checks performed and
what remains unresolved. Never claim a fix based only on updated documentation.

## Confirm proposals before changing the task

**Do not invent requirements or change the user's instructions. Any new proposal
must receive the user's explicit confirmation before implementation. A proposal
is not authorization.** Execute the already authorized scope as stated. Ask
before changing its method, parameters, filtering, data selection or outputs;
do not describe an assistant choice as something the user requested.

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


## Cache naming: check before creating directories

Cache paths must be shared by provider and data type, never named after a search
day, query, model or batch. Put request-specific artifacts in the configured
search output, not the persistent cache. Follow the [cache directory naming
rule](../../deepclust-retrieval/references/batch-protocol.md#cache-directory-names) before creating or moving a directory.

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

Requires explicit GEM genome/contig mapping; no automatic all-release resolver.

## Local implementation and cache

Cache: `Example per-search state and assets: ${SEARCH_OUTPUT}/nucleotide_by_db/nov2m07a/`.

Scripts:
- `scripts/deepclust/providers/novelfams/retrieve_nov2m07a_contigs.py`

Legacy run source key: `nov2m07a`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

Use official GEM release identifiers to identify the source genome, then supply verified protein-to-contig mapping and its original nucleotide FASTA. The current wrapper supports explicit mapping only.

## Verified investigation, failures and limits

Accession family: `NOV2M07A_…`.

Selected official NovelFams metadata are cached, but the original GEM gene-to-contig relationship is still missing. This is a source-mapping gap, not an inherent impossibility. Do not infer an exact nucleotide contig from a genome accession alone.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Verified provider URLs and cached source assets are documented below; source-specific gene-to-contig coverage remains a separate question.

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## Explicit parameters and external settings (2026-11-06)

Job inputs, run/protein IDs, cache/output paths, token-file paths and machine-specific
executable paths are now explicit CLI arguments. Earlier bare commands in dated
investigation notes describe the older interface; supply the required arguments
shown by --help. Do not reintroduce a personal run or accession as a script default.

All44 original Python modules/entrypoints in scripts/deepclust were audited.
Generic runtime defaults now live in `runtime_defaults.json`; pinned provider URLs,
release IDs, checksums and expected sizes/counts live in `source_releases.json`.
Both are beside the scripts. CLI options override runtime defaults; --defaults-file
and --sources-file accept external overrides. Job-specific inputs remain required
and are not silently selected from these bundled generic files. Launchers propagate
configuration-file overrides to child workers.

Current explicit job parameters and30 complete example invocations are in
`${SEARCH_OUTPUT}/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; live LOGAN presence uses --verify-http; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


## 2026-11-07: published NovelFams metadata cached

Official archive: https://zenodo.org/records/10242439 (v2, 2023-12-01).
The eight selected assets completed: 3,148,388,377 bytes,
verified against inventory size and published MD5. This supersedes earlier
statements that no bulk metadata URL/cache had been verified. The cache is
`${NOVELFAMS_CACHE}/`; `metadata_ready.json` records
immutable object paths/checksums and `catalogue/metadata_plan.json` pins selection.
Use the object path in `metadata_ready.json`; there are no named asset links.
All selected files: FESNov_families.fasta.tar.gz,
FESNov_families.trees.tar.gz, FESNov_fams_stats.tab,
genome2taxonomy.r202.tab, pLDDT_values.tab,
FESNov_fams_funct_hab_info.json.gz, plasflow.json.gz, seeker.json.gz.
The HMM and PDB bundles were not requested. The helper is
`scripts/deepclust/providers/novelfams/novelfams_metadata.py`; supply --cache, --inventory,
--record, --workers and every --files name explicitly. It reuses the shared
ProjectCache integrity/resume machinery and per-thread SQLite connections.

This is a genome-derived protein-family resource, not a protein-level assembly
like SRC/MERC. The selected Zenodo assets do not supply the complete original
nucleotide/genome/GFF archive. The advertised website Downloads page returned
404. Source assembly plus official native gene-to-contig mapping remains required.
Family FAA headers retain source@genome@native_gene@taxonomy, not contig IDs.
The inspected NOV2M07A FAA has GEM gene 3300013902_6_00463 and an exact matching
31-aa input sequence; that identity does not establish its source contig.
NOVH3AHU contains the documented UHGG and GMGB native identifiers. The UHGG
original embedded GFF resolves a full 153,351-nt contig; the current GMGB and
GEM parent-contig relationships remain unresolved. Do not sequence-remap to
newer genomes or treat a downloaded genome as a completed gene mapping.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
