---
name: deepclust-nr
description: "Retrieve source nucleotide records from NCBI NR protein accessions in DeepClust workflows; use for NCBI NR mapping, cache, download, or source-availability questions."
---

# NCBI NR retrieval

Read the [shared batch contract](../deepclust-retrieval/references/batch-protocol.md) before acting. It covers explicit decisions, storage and reporting.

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

Project repository: https://github.com/NLM-DIR/deepclust-retrieval.
Use the configured repository checkout (`REPOSITORY`).
Use the checkout's themed `scripts/deepclust/` directories for new edits and future jobs;
see `docs/code-layout.md` and `scripts/deepclust/layout.json` for current paths. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the NCBI NR procedure and investigation memo](references/memo.md) before acting.

For explicitly authorized internal IPG hash-to-representative-accession lookups,
read [the separate IPG hash-table reference](references/ipg-hash-lookup.md).
Its hash-only historical export does not contain accessions, and a returned
representative is not the complete set of NR or GenBank accessions.

IQ is retired: never query IQ or run its old mapping scripts. Query public IPG
first, then use ID → GLink → ID for supported versioned protein accessions,
even when IPG returned links. Retain the union by exact nucleotide accession/version,
with every source observation. GLink may expose accessible nucleotide records
absent from public IPG; validate actual coverage before claiming completeness.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Supply job inputs explicitly. See the [CLI configuration guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/scripts/deepclust/README.md#job-inputs-and-source-releases) for executable paths and release overrides.

When no nucleotide can be found, report the specific reason for each accession in the output, including the official suppression explanation where available. Keep request errors distinct from missing mappings.

Required mapping order: public IPG (also retaining coded_by and ELink evidence)
→ internal ID mapping → deduplicate the union without discarding source evidence.
Reuse verified nucleotide records, then try internal full-record retrieval and
public nuccore retrieval if needed. A failed mapping source leaves the census
incomplete even if some full records were retrieved. Use nr_internal_id.py with
explicit --public-cache and internal/job paths. The portable public-only route
must be explicitly selected and must not be reported as an internal/public union.
See the memo for configuration and exact validation boundaries.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](../deepclust-retrieval/references/batch-protocol.md#test-documentation-and-pdf-updates).
