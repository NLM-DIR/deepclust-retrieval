---
name: deepclust-img
description: "Retrieve source nucleotide records from JGI IMG protein accessions in DeepClust workflows; use for JGI IMG mapping, cache, download, or source-availability questions."
---

Before running any workflow, first read the applicable skills and inspect and reuse the existing scripts and documented procedures.

# JGI IMG retrieval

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

## Protein IDs remain unchanged

The user explicitly instructed: **“proteinID never changing”**. Preserve the
exact supplied protein ID across caches, current lookups and historical mapping
files. Match the same ID directly; do not infer renamed IDs, invent an old-to-new
map, or substitute another accession. “Old mapping” means an older mapping file
for the same protein IDs, not an identifier conversion. Identify the actual
file and provider before using it; do not apply an MGnify map to IMG IDs. A
missing mapping does not establish that a protein ID changed or was deleted.

## First rule: user decisions and database storage

The user explicitly requires: **Never decide anything without asking. Never guess.**
Follow choices already authorized; ask before any unspecified choice or change.
**Never create, build, stage, copy or benchmark a database in `/tmp` or another
system temporary directory.** A database is not temporary because it is being
built or tested. Use the explicitly configured VAST location. Ask before choosing
any other non-temporary location. This applies to database files and indexes of
any size. Configure database-test temporary paths explicitly on VAST as well.
Do not use a local-scratch database for a VAST performance comparison.

## First requirement: efficient batch processing

Design and validate this workflow for thousands of protein IDs and scaffold
sequences. Batch input/output, grouped provider requests, indexed lookups, shared
cache reuse, bounded concurrency and resumable per-item errors are required;
a successful one-protein example is not sufficient. Follow the
[batch-first contract](../deepclust-retrieval/references/batch-protocol.md#first-requirement-efficient-batch-processing).


## Check IMG connections first

Before sending a remote mapping or scaffold request, check the intended IMG browser route with the saved
cookie jar and validate its returned content. Use the existing `ImgWeb` client;
inspect sanitized response diagnostics if it reports a parser/identity error.
Do not equate HTTP 200 with authentication: IMG can return JavaScript that
redirects to JGI sign-in. A missing taxon in the request is a separate input
problem, not evidence that the gene/scaffold is absent. Preserve the actual
failure reason and do not reject retrieval merely because a parser found no row.

If the IMG/MER browser session is invalid, give this login URL immediately:
**https://img.jgi.doe.gov/cgi-bin/mer/main.cgi**. Explain that the local private
browser cookie jar must also be renewed; signing in alone does not update the
script's saved cookies. Follow the existing authentication procedure in the memo.
For a separate JGI Data Portal token failure, use **https://data.jgi.doe.gov/**;
that token does not renew IMG/MER browser access. Public IMG/Data Portal metadata
reachability does not prove the authenticated scaffold route works. After renewal,
check the same route again before resuming data requests.

## Cache misses require source lookup

For a requested protein-to-nucleotide mapping, nucleotide record or scaffold
length, query compatible permanent caches first. If the requested information
is missing, continue directly to the source database using its documented
access method and available credentials; do not stop at "not cached" or ask
permission merely to perform that lookup. If a taxon/project identifier is
missing locally, attempt provider-side identifier/project discovery before
reporting it unresolved. Cache misses are not evidence of source absence.
Persist verified new relationships and retrieved records in the common provider
cache with source provenance. Report the actual source result or concrete
blocker (for example authentication, service failure or unresolved identifiers),
and distinguish methods attempted from those unavailable. Respect existing
bulk-download/file-count approvals. Do not substitute protein length times
three for an observed full nucleotide contig/scaffold length.


## Review storage before large operations

Before large downloads, extraction, indexing, sorting or exports, apply the
[shared storage review](../deepclust-retrieval/references/batch-protocol.md#storage-review-before-large-operations):
check existing copies, estimate retained and peak temporary space, minimize
duplication, and monitor actual growth. Prefer compressed sources and streaming.
Do not duplicate metadata into an index when a key and source locator suffice.

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Before starting any operation that will create thousands of files, ask for the
user's explicit permission. This includes temporary fragments, cache objects,
logs and final outputs across all workers and stages, not only files per job.
Explain the estimated file count, total size, purpose, destination and retention,
and whether a design with fewer files is available. General approval to perform
a task does not authorize an undisclosed large file count. If file creation
unexpectedly grows into thousands, stop the affected producer and ask before
continuing; do not silently allow uncontrolled proliferation.

## Use the existing access scripts

Start with the maintained retrieval entry points; do not replace them with
ad hoc cache-only SQL checks. `scripts/deepclust/retrieval/retrieve_nucleotides.py` dispatches protein IDs;
`retrieve_img_batch.py` combines common caches, the configured Parquet export, online fallback and full-scaffold
retrieval. `map_img_requested_proteins.py` obtains scaffold IDs and lengths from
IMG for known-taxon proteins. For missing project metadata,
`jgi_download_metadata.py` queries the JGI Data Portal and saves its inventory;
`img_scaffold_web.py` implements the individual IMG detail-page access used by
the mapping/retrieval scripts. Resolve current paths through
`scripts/deepclust/layout.json` and pass explicit external configuration.
The batch mapper requires a verified numeric taxon: do not invent one or
claim it performed an online lookup when it stopped at local taxon resolution.

## Complete input reporting and automatic retrieval

For an explicitly requested IMG protein/hit table, use the resumable
`retrieve_img_batch.py` driver and `config/img-retrieval-batch.example.json`.
It joins verified prior exports and both common caches with local export mapping, online fallback and
direct downloads. Preserve all original columns/rows and report every unresolved
protein or occurrence. Full completion of a scaffold queue does not mean every
input protein has a mapped scaffold. Read the memo for current coverage and limits.

## Automatic discovery when the taxon is missing

Use `retrieve_img_batch.py` (also dispatched by `scripts/deepclust/retrieval/retrieve_nucleotides.py`).
For missing taxa still unresolved after the configured local export, composite Ga/J identifiers use the indexed public GOLD catalogue to obtain
candidate taxa; exact unchanged gene-detail identity and taxon must verify each
candidate before caching. Other missing cached taxa trigger authenticated IMG
Gene ID search, exact returned-ID
and link checks, then permanent taxon/name/genome caching before the existing
scaffold mapper runs. No-match, ambiguity and service failures remain distinct.
The standalone mapper still requires a known taxon. Read the automatic-discovery
section of the IMG memo for the query, provenance and validation contract.

## Local protein metadata and online fallback

Use the installed JGI protein Parquet export through `local_metadata_export`. The unified mapping driver reuses verified cache links and scans the export for outstanding native IDs. Local lookup needs no IMG browser session. Keep the exact supplied ID, observed taxon, original scaffold, length and provenance. [Installation and mapper configuration](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/img-local-metadata.md).

For records still unresolved locally with known native IDs and taxa, use the configured
**Expanded Gene List → paginated JSON table** route in
`map_img_requested_proteins.py`. The tested configuration is three concurrent
batches of 50. Reuse the permanent mapping cache, skip/report proteins without a
verified parent, and keep nucleotide retrieval separate. Individual protein-page
requests are retained for diagnostics and taxon discovery in the appendix.
Read the current guide and external configuration linked from the memo before
launching a new batch; do not recreate the slower per-protein loop by default.

## Cache naming: check before creating directories

Cache paths must be shared by provider and data type, never named after a search
day, query, model or batch. Put request-specific artifacts in the configured
search output, not the persistent cache. Follow the [cache directory naming
rule](../deepclust-retrieval/references/batch-protocol.md#cache-directory-names) before creating or moving a directory.

## Source-controlled workspace

Project repository: https://github.com/NLM-DIR/deepclust-retrieval (public).
Use the configured repository checkout (`REPOSITORY`).
Use the checkout's themed `scripts/deepclust/` directories for new edits and future jobs;
see `docs/code-layout.md` and `scripts/deepclust/layout.json` for current paths. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the JGI IMG procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current scope: retrieve full original nucleotide contigs for downstream TBLASTN.
Process only requested protein IDs. Preserve source files, official identifiers,
full-contig outputs and contig-location metadata. Source-file presence and an
exported, checked full contig are different checkpoints. Ask the user before
choosing an unspecified approach or expanding processing to additional records.

Use explicit job paths, accessions and external runtime/release configuration.

For this user's JGI/Globus work, use **tolstoy@nih.gov** for the account,
Globus username, notifications and replies. Verify the active JGI profile after
importing a replacement login response. Keep the credential watcher running with
`--watch --import-response` so new uploads activate automatically; the upload
file alone is not the downloader token. See the identity and token-activation procedure in
[restoration diagnostics](references/restoration-diagnostics.md).

Full project bundles and complete source files remain cached for reuse.

The current requested route is **direct full-scaffold exports: ten scaffolds
per request, three requests in parallel**. Use `run_img_mapped_downloads.py`
with explicit `export_request_fields`, `selection_source=official_mapping` and
`clear_downloaded_entries=false`; read or mutate no browser cart. Reuse the
permanent sequence cache and retain explicit missing-FASTA reports. The cart-loading and cleanup implementations have been removed. The provider
export action retains the name `ScaffoldCart_exportFasta`; this does not require
reading or populating the browser cart. See the memo for active worker status
and browser authentication renewal.

For failed tape-restoration submissions or missing web requests, read the
[JGI restoration diagnostics](references/restoration-diagnostics.md). Distinguish
provider staging capacity from personal quota and local storage. Never describe a
local queue as accepted by JGI without a provider request ID.

Transient request errors use delayed, bounded retries from external configuration.
Repeat only the configured read-only direct exports. Preserve checkpoints on
exhausted retries or validation failures. See the memo's current retry policy.

All resolved requested-protein relationships belong in the common permanent
mapping cache named in the memo. Persist them before cache checks and contig
deduplication. Batch directories must never hold the sole authoritative copy.

Official GeneName/GeneNameDisp annotations now persist in the common mapping
cache. Read the memo for the explicitly authorized, five-worker name backfill
and its pacing, resume and authentication-stop policy.

On November 13 the user authorized five parallel name batches of 50. Each
worker retains five-second request pacing; waves retain a five-second pause.
Only the coordinator writes SQLite. A numeric gene with an empty returned taxon
is reported as taxon_not_returned; no taxon or name is guessed. Successful
batches are checkpointed even when another batch fails authentication.

## Scaffold identifiers and lengths only

For a protein list requiring only parent identifiers and full scaffold lengths,
use `scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only`. Its IMG adapter checks verified relationships and configured Parquet records before remote
taxon discovery and expanded-table mapping, persists common mappings and exports
metadata without calling scaffold export/download code. Supply the same common
IMG mapping/project/catalogue paths and browser settings. No sequence cache or
FASTA output is needed for this mode.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](../deepclust-retrieval/references/batch-protocol.md#test-documentation-and-pdf-updates).
