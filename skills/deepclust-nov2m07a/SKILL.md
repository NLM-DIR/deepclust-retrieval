---
name: deepclust-nov2m07a
description: "Retrieve source nucleotide records from NOV2M07A protein accessions in DeepClust workflows; use for NOV2M07A mapping, cache, download, or source-availability questions."
---

# NOV2M07A retrieval

Read [the NOV2M07A procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Current implementation boundary: Requires explicit GEM genome/contig mapping; no automatic all-release resolver.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
