---
name: deepclust-metaclust
description: "Retrieve source nucleotide records from Metaclust proteins and UniParc UPI accessions, including official GenBank and historical source references; use for mapping, cache, download, or source-availability questions."
---

# Metaclust retrieval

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

Project repository: https://github.com/tolstoy-cbb/deepclust-retrieval (private).
Use the configured repository checkout (`REPOSITORY`).
Use the checkout's themed `scripts/deepclust/` directories for new edits and future jobs;
see `docs/code-layout.md` and `scripts/deepclust/layout.json` for current paths. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the Metaclust procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

## UniParc UPI to full nucleotide records

For UPI accessions, follow the maintained
[UPI retrieval procedure](references/memo.md#upi-retrieval-procedure).
A UPI identifies a protein sequence, not a nucleotide accession. Check the
permanent caches, then the exact UniParc entry and its complete source-reference
stream, including inactive references. Use the existing GenBank/IPG/BV-BRC bridge;
follow historical WormBase or patent/publication references when it has no link.
The mapping-only driver has no live UniParc adapter: its
`metadata_only_adapter_unavailable` result requires this follow-up, not an
absence claim. When nucleotide retrieval is requested, enable `genbank_bridge`
in the full retrieval configuration and omit `--mapping-only`.

Preserve the supplied protein ID, original scaffold ID, release/project context,
all recovered relationships, and complete nucleotide records. Store verified
results in the common sequence and metadata caches and refresh the requested
report from those caches. Do not stop after producing a batch-local FASTA.

Current implementation boundary: Implemented INSDC, UniParc/GenBank/IPG and PATRIC mapping, original JGI scaffold acquisition, and OM-RGC/Tara retrieval. Some source IDs remain unresolved; check live receipts.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings remain in `scripts/deepclust/runtime_defaults.json` and `scripts/deepclust/source_releases.json`; inspect --help and the memo's explicit-configuration update before reusing older commands.

## Project protein hashes for difficult JGI FD accessions

For `metaclust_all_<portal>_FD_contig_...` IDs, use the maintained
`metaclust_img_mapping.py` adapter and the [FD hash-index procedure](references/memo.md#fd-protein-sequence-hash-to-official-scaffold).
Stream the project protein FASTA once, retaining only accession/SHA-256 pairs
and provenance in the per-project cache, never the full protein file. Reuse
that index for future proteins. Preserve all duplicate-sequence accessions;
verify the official original-scaffold ID before retrieving full scaffold DNA.
Supply input AA sequences explicitly. No approximate matching, translation,
implicit sequence normalization or full nucleotide assembly download is authorized.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](../deepclust-retrieval/references/batch-protocol.md#test-documentation-and-pdf-updates).
