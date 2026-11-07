---
name: logan-accession-presence
description: Check whether SRA runs or SRA-derived protein accessions have LOGAN contig or unitig objects, using the local catalogue and optional live HTTP checks without downloading assemblies.
---

# LOGAN accession presence

Read [the procedure and evidence memo](references/memo.md).
Reuse the local catalogue before acquiring metadata. Distinguish contig/unitig
availability, old catalogue evidence, live404, forbidden access and network errors.
Preserve input rows and report run and protein counts separately. Presence alone
is not a protein-to-contig mapping. Update the memo after new verified findings.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
