---
name: deepclust-img-vr
description: "Retrieve source nucleotide records from IMG/VR protein accessions in DeepClust workflows; use for IMG/VR mapping, cache, download, or source-availability questions."
---

# IMG/VR retrieval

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

Read [the IMG/VR procedure and investigation memo](references/memo.md) before acting.

Current implementation boundary: Full source cache, native-ID membership counter, BGZF nucleotide index builder and cache-only batch resolver implemented. Check live ready receipts before extraction. Legacy-name/taxon/bin-contig ambiguities remain candidates. For proviral regions, count matching whole-scaffold IMG/VR records and optionally reuse the IMG/M cache before reporting full-host gaps.

Use [the batch cache guide](references/batch-cache.md) for build/extract commands and output interpretation.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Supply job inputs explicitly. See the [CLI configuration guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/scripts/deepclust/README.md#job-inputs-and-source-releases) for executable paths and release overrides.

For this user, JGI account identity, Globus username, notifications and replies
must use **tolstoy@nih.gov**. Keep the complete IMG/VR viral release distinct from
the selected IMG parent-project acquisition. Refresh full-host retrieval from
completed indexes before requesting more files. Token activation and identity
checks are covered in the linked JGI restoration diagnostics.

For failed tape-restoration submissions or missing web requests, read the
[JGI restoration diagnostics](../deepclust-img/references/restoration-diagnostics.md). Distinguish
provider staging capacity from personal quota and local storage. Never describe a
local queue as accepted by JGI without a provider request ID.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](../deepclust-retrieval/references/batch-protocol.md#test-documentation-and-pdf-updates).
