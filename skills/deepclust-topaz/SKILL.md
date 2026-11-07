---
name: deepclust-topaz
description: "Retrieve source nucleotide records from TOPAZ protein accessions in DeepClust workflows; use for TOPAZ mapping, cache, download, or source-availability questions."
---

# TOPAZ retrieval

Read [the TOPAZ procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: original public OSF MAG files are accessible; both current hits were resolved by exact original GFF IDs and verified FAA sequences. General automatic source-MAG discovery remains unimplemented. See the dated memo and TOPAZ_cache receipts.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
