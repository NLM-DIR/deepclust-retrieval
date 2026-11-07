---
name: deepclust-metaclust
description: "Retrieve source nucleotide records from Metaclust protein accessions in DeepClust workflows; use for Metaclust mapping, cache, download, or source-availability questions."
---

# Metaclust retrieval

Read [the Metaclust procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: Implemented INSDC, UniParc/GenBank/IPG and PATRIC mapping, original JGI scaffold acquisition, and OM-RGC/Tara retrieval. Some source IDs remain unresolved; check live receipts.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
