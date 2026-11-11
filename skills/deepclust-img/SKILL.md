---
name: deepclust-img
description: "Retrieve source nucleotide records from JGI IMG protein accessions in DeepClust workflows; use for JGI IMG mapping, cache, download, or source-availability questions."
---

# JGI IMG retrieval

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

## Current primary mapping method

For explicit IMG proteins with known native IDs and taxa, use the verified
**Expanded Gene List → paginated JSON table** route in
`map_img_requested_proteins.py`. The tested configuration is three concurrent
batches of 50. Reuse the permanent mapping cache, skip/report proteins without a
verified parent, and keep nucleotide retrieval separate. Individual protein-page
requests are retained for diagnostics and taxon discovery in the appendix.
Read the current guide and external configuration linked from the memo before
launching a new batch; do not recreate the slower per-protein loop by default.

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

Current scope: retrieve full original nucleotide contigs for downstream TBLASTN.
Process only requested protein IDs. Preserve source files, official identifiers,
full-contig outputs and contig-location metadata. Source-file presence and an
exported, checked full contig are different checkpoints. Ask the user before
choosing an unspecified approach or expanding processing to additional records.

Use explicit job paths, accessions and external runtime/release configuration.

For this user's JGI/Globus work, use **tolstoy@nih.gov** for the account,
Globus username, notifications and replies. Verify the active JGI profile after
importing a replacement login response; a newly saved response is not necessarily
the token used by workers. See the identity and token-activation procedure in
[restoration diagnostics](references/restoration-diagnostics.md).

Full project bundles and complete source files remain cached for reuse.

The current requested route is **direct full-scaffold exports: ten scaffolds
per request, three requests in parallel**. Use `run_img_mapped_downloads.py`
with explicit `export_request_fields`, `selection_source=official_mapping` and
`clear_downloaded_entries=false`; read or mutate no browser cart. Reuse the
permanent sequence cache and retain explicit missing-FASTA reports. Cart mode
is inactive. If cart mode is requested again, the last authorized capacity
was 1,000 scaffolds; preserve all cached contigs when resetting a cart. Scaffold Search History
Cart counts history lines, not scaffold selections. See the memo for status
paths and authentication renewal.

For failed tape-restoration submissions or missing web requests, read the
[JGI restoration diagnostics](references/restoration-diagnostics.md). Distinguish
provider staging capacity from personal quota and local storage. Never describe a
local queue as accepted by JGI without a provider request ID.

Transient request errors use delayed, bounded retries from external configuration.
Reconcile exact cart membership before retrying uncertain uploads; never blindly
repeat a cart mutation. Preserve checkpoints on exhausted retries or validation
failures. See the memo's current retry policy.

All resolved requested-protein relationships belong in the common permanent
mapping cache named in the memo. Persist them before cache checks and contig
deduplication. Batch directories must never hold the sole authoritative copy.
