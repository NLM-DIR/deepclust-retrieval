---
name: logan-accession-presence
description: Check whether SRA runs or SRA-derived protein accessions have LOGAN contig or unitig objects, using the local catalogue and optional live HTTP checks without downloading assemblies.
---

# LOGAN accession presence

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Read [the procedure and evidence memo](references/memo.md).
Reuse the local catalogue before acquiring metadata. Distinguish contig/unitig
availability, old catalogue evidence, live404, forbidden access and network errors.
Preserve input rows and report run and protein counts separately. Presence alone
is not a protein-to-contig mapping. Update the memo after new verified findings.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.
