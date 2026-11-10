---
name: deepclust-metaclust
description: "Retrieve source nucleotide records from Metaclust protein accessions in DeepClust workflows; use for Metaclust mapping, cache, download, or source-availability questions."
---

# Metaclust retrieval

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

Read [the Metaclust procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: Implemented INSDC, UniParc/GenBank/IPG and PATRIC mapping, original JGI scaffold acquisition, and OM-RGC/Tara retrieval. Some source IDs remain unresolved; check live receipts.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
