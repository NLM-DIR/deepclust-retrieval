---
name: deepclust-img
description: "Retrieve source nucleotide records from JGI IMG protein accessions in DeepClust workflows; use for JGI IMG mapping, cache, download, or source-availability questions."
---

# JGI IMG retrieval

## Source-controlled workspace

Project repository: https://github.com/tolstoy-cbb/deepclust-retrieval (private).
Local checkout: `/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval`.
Use the checkout's `scripts/deepclust/` for new edits and future jobs. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the JGI IMG procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: full-project acquisition and persistent gene-to-contig/FASTA indexing resumed by explicit user request. Browser targeted export was validated but rejected for scale; the large Workspace FASTA job fails on a missing server BioPerl dependency. Read the latest memo before reusing historical scaffold-only instructions.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.

For this user's JGI/Globus work, use **tolstoy@nih.gov** for the account,
Globus username, notifications and replies. Verify the active JGI profile after
importing a replacement login response; a newly saved response is not necessarily
the token used by workers. See the identity and token-activation procedure in
[restoration diagnostics](references/restoration-diagnostics.md).

Current user policy (2026-11-06): return to
full project bundles/complete annotation-and-assembly pairs, re-download previously
available deleted project data, and retain full data plus protein-to-contig and FASTA
byte-offset indexes persistently for future BLAST runs. This authorization also
covers the Metaclust JGI bridge using the shared cache. Use explicit
--acquisition-mode whole_project; preserve and reconcile restoration receipts.
The earlier deletion was intentional but its retention policy has now changed.

For failed tape-restoration submissions or missing web requests, read the
[JGI restoration diagnostics](references/restoration-diagnostics.md). Distinguish
provider staging capacity from personal quota and local storage. Never describe a
local queue as accepted by JGI without a provider request ID.
