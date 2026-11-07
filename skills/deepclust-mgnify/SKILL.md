---
name: deepclust-mgnify
description: "Retrieve source nucleotide records from MGnify protein accessions in DeepClust workflows; use for MGnify mapping, cache, download, or source-availability questions."
---

# MGnify retrieval

Read [the MGnify procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: the complete2026_07occurrence metadata scan mapped41,343of49,225requested proteins. Full-contig retrieval is running with four explicitly configured workers and shared assembly indexes. Pipeline4.1currently uses processed-assembly downloads;5.0can fetch individual contigs. Check live receipts for counts.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
