---
name: deepclust-nr
description: "Retrieve source nucleotide records from NCBI NR protein accessions in DeepClust workflows; use for NCBI NR mapping, cache, download, or source-availability questions."
---

# NCBI NR retrieval

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Before starting any operation that will create thousands of files, ask for the
user's explicit permission. This includes temporary fragments, cache objects,
logs and final outputs across all workers and stages, not only files per job.
Explain the estimated file count, total size, purpose, destination and retention,
and whether a design with fewer files is available. General approval to perform
a task does not authorize an undisclosed large file count. If file creation
unexpectedly grows into thousands, stop the affected producer and ask before
continuing; do not silently allow uncontrolled proliferation.

## Source-controlled workspace

Project repository: https://github.com/tolstoy-cbb/deepclust-retrieval (private).
Local checkout: `/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval`.
Use the checkout's `scripts/deepclust/` for new edits and future jobs. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

Read [the NCBI NR procedure and investigation memo](references/memo.md) before acting.
Use the shared [batch retrieval contract](../deepclust-retrieval/references/batch-protocol.md).

Prefer the internal ID NucWPLinks + ID2 route for WP accessions when the internal network and tools are available. All 30 public-only suppressed failures were recovered this way. Preserve public coded_by, single-accession official IPG groups and direct ELink as fallback procedures. Use nr_mapping_audit.py for a read-only accession audit with suppression evidence; distinguish newly mapped proteins from downloaded full contigs.

Reuse the documented cache and original release. Check live receipts before reporting status.
Preserve all BLAST rows and official identifier mappings. Do not replace original source
contigs with CDS or sequence-remapped newer assemblies. Record new verified steps and
failed approaches in this source's memo and synchronize the installed and repository copies.

Use explicit job paths/accessions. Generic defaults and pinned source settings are external JSON files beside the scripts; inspect --help and the memo's explicit-configuration update before reusing older commands.

When no nucleotide can be found, report the specific reason for each accession in the output, including the official suppression explanation where available. Keep request errors distinct from missing mappings.

Required fallback order: internal protein-to-nucleotide mapping → public official mapping if needed → internal full nucleotide retrieval → public full nucleotide retrieval if needed. Check validated caches first. Use nr_internal_id.py with explicit --public-cache as well as all internal/job paths. Preserve separate mapping/retrieval evidence and partial successes; report a specific failure reason for each unresolved link. The legacy public-only entrypoint remains available.
