---
name: deepclust-mgnify
description: "Retrieve source nucleotide records from MGnify protein accessions in DeepClust workflows; use for MGnify mapping, cache, download, or source-availability questions."
---

# MGnify retrieval

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

## Source-controlled workspace

Project repository: https://github.com/tolstoy-cbb/deepclust-retrieval (private).
Local checkout: `/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval`.
Use the checkout's `scripts/deepclust/` for new edits and future jobs. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the MGnify procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: the complete 2026_07 occurrence scan mapped
41,343 of 49,225 requested proteins. The original acquisition worker finished;
check live receipts for subsequent recovery counts. Pipeline 4.1 uses reusable
processed-assembly indexes, 5.0 supports individual full-contig retrieval, and
missing official routes can use an explicit exact versioned ENA contig accession.
Always audit occurrence coverage: a protein with one retrieved occurrence can
still have other unresolved occurrences. Read the targeted recovery procedure
before retrying old classifications.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.

For request errors, use [targeted recovery](references/error-recovery.md). Preserve classified misses and active workers; avoid broad --retry-unresolved.

For pinned-release misses, use [the exact-ID and historical-metadata investigation procedure](references/metadata-misses.md).
