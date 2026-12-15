---
name: deepclust-src
description: "Retrieve source nucleotide records from SRC protein accessions in DeepClust workflows; use for SRC mapping, cache, download, or source-availability questions."
---

Before running any workflow, first read the applicable skills and inspect and reuse the existing scripts and documented procedures.

# SRC retrieval

## Remote LOGAN retrieval

For LOGAN retrieval and run-level TBLASTN, read the requested release directly from the remote LOGAN source on each new request. Do not read from or populate a persistent local LOGAN cache. Retain requested full contigs, their source identifiers and the search results in the job output. For run-level TBLASTN, stream the requested S3 object through zstd decompression into TBLASTN with `-subject -`. Check the exit status of the S3 transfer, decompressor and TBLASTN before reporting results.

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

## First requirement: efficient batch processing

Design and validate this workflow for thousands of protein IDs and scaffold
sequences. Batch input/output, grouped provider requests, indexed lookups, shared
cache reuse, bounded concurrency and resumable per-item errors are required;
a successful one-protein example is not sufficient. Follow the
[batch-first contract](../deepclust-retrieval/references/batch-protocol.md#first-requirement-efficient-batch-processing).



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

Read [the SRC procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

For SRC and MERC same-run TBLASTN, retain the full matched contig and label the result as a similarity candidate. Record the run accession, LOGAN release, query and search settings.

For an authorized batch use `scripts/deepclust/providers/logan/search_logan_proteins.py` with an
external configuration. It groups queries by run and supports parallel processes,
common candidate SQLite storage, delayed retries and resume. The November 12
SRC batch has explicit approval for the estimated 2,050 BLAST files plus discussed
provenance/log handling. Delete owned LOGAN downloads after validated database
construction and clean successful logs. This approval is specific to that batch.

For the current retrieval scope, select only proteins passing member-level
E-value < 0.01 in either refined representative or fresh full DIAMOND search.
Use search_union; a qualifying hit in one source is sufficient. The old expanded
protein table supplies AA, not eligibility. Never schedule every expanded member
or substitute its representative's HSP score for a measured member alignment.
Check the selection manifest before starting or resuming a batch. A stopped
batch with different selection rules must not be resumed as the current scope.

Reuse the documented cache and original release. Check live receipts before reporting status.
For explicitly requested raw-read reconstruction, use `scripts/deepclust/search/assemble_sra_protein.py`
and NCBI `saute_prot` as described in the memo. Require an explicit genetic code;
retain complete graph/FASTA outputs as new assembly candidates. The installed
binary passed a synthetic assembly test and live retrieval of ERR1700690. That
protein trial produced no assembly; inspect the memo before interpreting seed counts.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings remain in `scripts/deepclust/runtime_defaults.json` and `scripts/deepclust/source_releases.json`; inspect --help and the memo's explicit-configuration update before reusing older commands.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](../deepclust-retrieval/references/batch-protocol.md#test-documentation-and-pdf-updates).
