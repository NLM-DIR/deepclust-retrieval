---
name: deepclust-agnostos
description: "Retrieve source nucleotide records from AGNOSTOS protein accessions in DeepClust workflows; use for AGNOSTOS mapping, cache, download, or source-availability questions."
---

# AGNOSTOS retrieval

Read [the AGNOSTOS procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: Published gene/contig mapping implemented; source nucleotide recovery remains conditional for HMP, OSD and Malaspina.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
