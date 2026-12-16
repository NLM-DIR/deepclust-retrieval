---
name: deepclust-merc
description: "Retrieve source nucleotide records from MERC protein accessions in DeepClust workflows; use for MERC mapping, cache, download, or source-availability questions."
---

# MERC retrieval

Use `scripts/deepclust/providers/logan/merc_logan_tblastn.py` for one query or `search_logan_proteins.py` in the same directory for a batch. For each new LOGAN run search, stream the requested release from S3 through zstd into TBLASTN with `-subject -`. Check all three exit codes and save the full matching contigs, source IDs and alignments in the job output.

## Remote LOGAN retrieval

For LOGAN retrieval and run-level TBLASTN, read the requested release directly from the remote LOGAN source on each new request. Do not read from or populate a persistent local LOGAN cache. Retain requested full contigs, their source identifiers and the search results in the job output. For run-level TBLASTN, stream the requested S3 object through zstd decompression into TBLASTN with `-subject -`. Check the exit status of the S3 transfer, decompressor and TBLASTN before reporting results.

Read the [shared batch contract](../deepclust-retrieval/references/batch-protocol.md) before acting. It covers explicit decisions, storage and reporting.

## First requirement: efficient batch processing

Design and validate this workflow for thousands of protein IDs and scaffold
sequences. Group provider requests, bound concurrency, and record per-item errors.
For LOGAN, group the queries by run and stream each run from the remote release;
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

Project repository: https://github.com/NLM-DIR/deepclust-retrieval.
Use the configured repository checkout (`REPOSITORY`).
Use the checkout's themed `scripts/deepclust/` directories for new edits and future jobs;
see `docs/code-layout.md` and `scripts/deepclust/layout.json` for current paths. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the MERC procedure and investigation memo](references/memo.md) before acting.

Current implementation boundary: All10 source SRA runs for the example14 MERC proteins are present in LOGAN (9 contig,1 unitig-only). A protein-to-specific-LOGAN-record map is not yet established.

Use the remote release for LOGAN. Check the job receipt before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace full source records with CDS. The user authorized the documented one-protein same-run LOGAN TBLASTN trial; report similarity/coverage and distinguish candidates from exact matches. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Supply job inputs explicitly. See the [CLI configuration guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/scripts/deepclust/README.md#job-inputs-and-source-releases) for executable paths and release overrides.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](../deepclust-retrieval/references/batch-protocol.md#test-documentation-and-pdf-updates).
