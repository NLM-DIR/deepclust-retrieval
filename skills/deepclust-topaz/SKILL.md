---
name: deepclust-topaz
description: "Retrieve source nucleotide records from TOPAZ protein accessions in DeepClust workflows; use for TOPAZ mapping, cache, download, or source-availability questions."
---

# TOPAZ retrieval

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

Read [the TOPAZ procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: original public OSF MAG files are accessible; both current hits were resolved by exact original GFF IDs and verified FAA sequences. General automatic source-MAG discovery remains unimplemented. See the dated memo and TOPAZ_cache receipts.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
