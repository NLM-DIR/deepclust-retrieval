# IMG/M: current retrieval procedure

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Reviewed 2026-11-09. The selected workload uses complete project downloads cached
for reuse. The earlier scaffold-only acquisition policy is superseded. Do not
delete existing local bundles or indexes during JGI-side troubleshooting.

## Full-contig retrieval for TBLASTN

Cache: `/netmnt/vast01/gp/home/tolstoy/IMG_cache`.
Keep downloaded source files, provider inventories, checksums, restoration request
records, retrieved full contigs and contig byte locations. The requested search
uses full nucleotide contigs. Work only on the supplied protein IDs and preserve
all input BLAST columns, sequences, duplicate rows and exact source relationships.

Use compatible official annotation and nucleotide source versions to identify the
requested protein's parent contig. An RFAM/rRNA-only track cannot substitute for
the source CDS annotation. Raw `final.contigs.fasta` identifiers may differ from
the matching annotated `.assembled.fna`; a verified crosswalk is required before
accepting an alternative identifier namespace. Export the complete nucleotide
record rather than slicing the coding interval. Do not translate unless requested.

Ask the user before choosing an unspecified approach. Cache metadata and source
file records are not evidence that a protein's full contig has been exported.
The current original-hit counts and per-provider retrieval results are recorded in
`data/project-evidence.json` and the canonical PDF. Consult the live job receipt for worker state.

## Alternatives and diagnosed limitations

Authenticated selected-scaffold export remains optional for small requests:
[guide](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/img-scaffold-retrieval.md).
It is not the primary bulk workflow: the tested immediate endpoint limits export
to ten scaffolds, and the tested large Workspace background export failed with
missing `Bio/Perl.pm`. Bearer authentication to the Data Portal is distinct from
IMG browser authentication.

JGI restoration and Globus staging returned HTTP 500 in the tested parent-project
batch. A forwarded JGI reply acknowledged maintenance; no confirmed completion
date or backend cause was established. Ordinary downloads of ready files and
Globus tutorial transfers are separate capabilities. Do not diagnose local disk,
large file size or an incorrect user identity from a staging 500 alone.
Use **tolstoy@nih.gov** for this user's JGI/Globus identity.

Detailed API payloads: [JGI reference](../../deepclust-retrieval/references/jgi-img.md).
Restoration failure analysis: [diagnostics](restoration-diagnostics.md).
Globus consent, destination collection and JGI staging:
https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/globus-jgi.md
Official API: https://files.jgi.doe.gov/apidoc/

## Evidence and maintenance

Current counts, dated provider failures and result fingerprints belong in the
single `data/project-evidence.json` and `docs/project-report.md`, rather than in
appended progress logs here. Preserve historical receipts; replace obsolete
operational instructions when policy or implementation changes.
Use explicit input, cache, output and executable paths. Runtime and source-release
settings live in external configuration. Never store tokens in documentation.
Canonical workflow: https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/workflow.md

## Explicit protein-list retrieval through IMG/MER

`retrieve_img_online_contigs.py --config /absolute/job.json` processes only the
supplied TSV (`protein`, `native`, `taxon` plus preserved input columns). It reads
the official authenticated protein detail page, verifies its exact native ID,
and follows the explicit Scaffold Source link and full length. It does not infer
a scaffold by trimming a protein identifier. Cache lookups use the exact taxon,
scaffold and compatible full length, with existing result FASTAs also reusable.
Only missing records are uploaded through Scaffold Cart and exported as full
nucleotide scaffolds in configured batches respecting the immediate export limit.
This route does not create a Gene Cart entry or a project-wide gene index.
The job runs under nohup, publishes checked batch FASTAs and per-protein mappings,
and retries transient read/export errors using external delay settings.
Exhausted retries, authentication and validation failures stop the job. It does
not remove cart entries automatically. The number of unique
contigs can be smaller than the number of requested proteins. Runtime paths,
request limits and credential paths are explicit external configuration fields.

For cart preparation without sequence download, use
`prepare_img_scaffold_cart.py --config /absolute/job.json`. Supply an explicit
protein TSV, target number of distinct uncached scaffolds and upload batch size.
It maps exact official relationships, skips reusable cached contigs and prior
result FASTAs and verifies uploaded cart membership. Uncertain uploads are
reconciled before delayed retries; exhausted retries or validation failures stop
the job.
`download_img_scaffold_cart.py` consumes an explicit frozen cart snapshot and
external settings; it checks all full records before any configured removal.
For an explicit complete mapping pass without cart mutations, use
`map_img_requested_proteins.py --config /absolute/job.json`. This command
consumes every input protein rather than stopping at a scaffold-count target.
Its external configuration specifies the input/output, source settings, browser
session, concurrency, retries and permanent mapping cache. Each relationship is
saved in that shared cache before the window checkpoint advances. Use `--resume`
with unchanged input fingerprint and configuration after a stopped job; the
interrupted window is replayed through the cache. Batch JSONL files are audit
exports only. Mapping completion does not mean nucleotide download completion. The saved browser cookie jar currently
contains imported session cookies without an explicit expiry. Copy as cURL
does not carry original cookie-expiry attributes; their absence in the jar is
an import convention, not proof of the original browser-cookie lifetime. Do
not promise a fixed login lifetime or confuse it with Data Portal token expiry.

Cart preparation accepts an explicit `mapping_workers` in its external config.
Only protein-detail GET requests run concurrently, with one HTTP session per
thread and at most the configured number in flight. Cache checks and all cart
uploads remain serial. Use `benchmark_img_mapping.py` with explicit sample and
worker-level configuration for provider-specific measurements; do not describe
the highest tested level as a server limit. Each sample must agree with a saved
verified scaffold relationship. A transient request first uses configured delayed retries. An exhausted or
nontransient failure stops further submissions and allows in-flight read-only
requests to finish.
An explicit `resume_checkpoint` can continue the same input fingerprint and
scaffold target. The worker reconstructs durable official mappings, reconciles
live cart membership and full lengths, preserves both uploaded and pending IDs,
and resumes at the saved consumed-input offset. Unknown cart entries cause a
stop without cart mutation. Numerical benchmark results belong in the single
project evidence JSON and report.

After `scaffold_not_in_cart`, stop and preserve the exact requested IDs. When
continuation is authorized, read the live cart again before re-uploading: a later
read can contain all IDs that were missing from the immediate verification.
Reconcile exact membership and lengths. Resume retries only still-missing saved
entries before mapping new inputs, and clears obsolete failure fields from its
active status while preserving the failed checkpoint. Do not claim that a
cart-verification failure proves absent scaffolds or establish a provider-side
root cause from later successful visibility alone.

The canonical report now has a separate "IMG/JGI interface calls: reusable
reference" section. It lists the inspected browser form actions and dynamic
cart pagination, protein/scaffold detail calls, Workspace and Gene Cart
alternatives, project/IMGVR inventory, restoration/status/history, direct and
grouped downloads, Globus staging and OAuth refresh boundaries. Consult that
section for sanitized examples. Public API schema snapshots and fingerprints
are linked from `IMG_interface_call_reference_20261110` in the consolidated
evidence. Browser controls are observations, not a guaranteed public API;
retain current hidden fields and discover the live action rather than guessing.

For a parallel `network_error`, the status's current_protein marks the first
protein of the submitted window, not necessarily the request that failed.
Reconstruct that window from the saved consumed-input offset. Read-only replay
can test exact mappings and authentication without changing carts or restarting
the job. Successful serial and parallel replay does not establish the historical
network cause. Earlier status receipts retain only the generic reason, so do not
claim a timeout/reset subtype without a request-level exception record.

## Delayed retry policy

`img_request_retry.py` reads generic delays from external runtime_defaults.json;
a job can override `retry_delays_seconds` and `cart_retry_delays_seconds`. The
current values are 30, 60 and 120 seconds: three retries after the initial attempt.
Network errors and HTTP 429/5xx receive delayed read retries. The explicit
full-Scaffold-Cart FASTA POST is safe to repeat and uses the same read policy.
Cart-upload POSTs are not blindly repeated: after the cart retry delay, reread
exact live IDs and lengths and send only still-missing entries. A delayed
verification that finds every ID succeeds without a second upload.
Authentication failures and identity/length/alphabet conflicts remain fatal.
Exhausted retries preserve progress and stop. Explicit `request_log` records
sanitized request URLs, error class/status, timing and each scheduled retry;
credentials, cookie values and HTTP headers are never logged. Current mapping,
end-to-end retrieval and cart-download helpers configure the shared read policy.

The report ends with an IMG browser-session renewal appendix. On authentication
failure, the user opens the authenticated mer/main.cgi document in Chrome and
saves Copy as cURL (bash) to the established private input file, never chat.
Parse the file as inert text with the deployed img_chrome_session.py helper;
verify exact read-only mapping with the renewed jar. Replace loaded worker
sessions by resuming from the latest saved checkpoint. A changed cookie file
alone does not refresh in-memory sessions. The cart may not persist across
logins: reconcile actual IDs/lengths and restore missing saved selections only.

## Permanent requested-protein mapping cache

Canonical relationships live at
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/protein_contig_mappings.sqlite`,
independent of every batch output. Pass `mapping_cache` and
`mapping_cache_timeout_seconds` explicitly in online job configuration. The
shared cache is populated only from resolved exports and requested-protein
lookups. Save every verified relationship before contig-cache checks or
scaffold deduplication, including aliases, one-to-many links, cached-contig
matches and successful responses from a parallel window whose other request
fails. Batch JSONL files are execution exports, never the only mapping copy.
`img_mapping_cache.py --config /absolute/import.json` imports resolved IMG TSV,
IMG/VR TSV and online JSONL with source hashes, original fields and context.
IMG original scaffolds, IMG/VR viral catalogue records/regions, versions and
legacy candidates remain separate. Records are deduplicated by content, not by
job ID. A complete official response can be reused directly; a unique consistent
verified imported IMG parent can be reused without claiming a complete response.
Ambiguous/multiple versioned parents require official lookup; candidates are
not promoted. Source imports retain their provenance and do not require their
batch files to exist for later cache lookups.

## Source inspection and cart-independent batch mapping

Read the canonical report's "Batch mapping through Expanded Gene List" section.
A historical public IMG-ProPortal source tree (commit
`a913052644cfffa5ddc8ec93d6ce1b65e65e4040`, 2018-04-25) revealed
`section=MetaGeneTable&page=showExpandGeneTable&expand_gene_table=inc_gene_scaf`
with repeated URL-encoded `gene_oid=TAXON assembled NATIVE_ID` values. A live
24-protein test on 2026-11-10 returned exact scaffold and full-length agreement
for all requested IDs in 13.031 seconds including the JSON table request.
No cart mutation is needed. Follow the response's actual YUI DataSource
`json_proxy.cgi` URL and pagination; dynamic cache/session parameters must stay
private and must never be hardcoded. Check exact IDs, taxon, assembled status,
length, completeness and ambiguity before saving to the permanent cache.
Large/mixed-project batches and error behavior remain untested. The production
mapper was not switched by this investigation. Historical internal `.sdb`/ZIP
paths are server filesystem paths, not demonstrated download endpoints.
Evidence receipts: `IMG_cache/catalogue/IMG_core_requests_20261110/`.

## Production batch mapper

`map_img_requested_proteins.py` supports explicit external
`mapping_method=expanded_table`, `mapping_batch_size` and `mapping_workers`.
The coordinator sends a batch to `img_batch_mapping.py`, checks the complete
paginated table, reuses the permanent cache and preserves every valid returned
relationship while reporting and skipping a missing requested ID. Exact identities, taxa,
assembled type, same-origin scaffold links and positive full lengths are checked;
conflicts stop the job. Batch observations are authoritative relationships but
are not marked as complete detail-page occurrence enumerations.
`--resume` permits method/batch-size/concurrency changes while preserving the
input fingerprint and all other job configuration. Each upgrade is recorded in
`resume_requests.jsonl`; an interrupted window is replayed through the cache.

On 2026-11-10 the 73420-input job resumed from 1416 processed proteins using
batches of 50. The preceding 50-protein test spanned 15 datasets, returned all
requested mappings and full lengths in 8.746 seconds, and agreed with prior
individual-page results. That is a small measured sample, not a promised bulk
throughput. The previous individual mapper was stopped; only the replacement
worker was launched. Neither mapping mode changes either cart.

On the user's request, the production job subsequently switched to three
concurrent batches of 50, resuming at 2316 completed proteins.
`ParallelBatchMapper` gives every thread an independent HTTP session and SQLite
connection. A failed batch stops new work; in-flight batches finish and persist
valid relationships before shutdown. A 150-protein fixture tests three concurrent
50-protein batches and retention of both successful batches when the third fails.
The live 3x50 test spanned 44 taxa and verified all 150 scaffold IDs/full lengths
against saved individual mappings in 13.044 seconds. No cart mutation occurred.
A production checkpoint advances after a successful group of up to three batches;
an interrupted group replays through the permanent cache without skipping inputs.

## Skip and report proteins without a verified mapping

User instruction on 2026-11-10: if a protein cannot be mapped, skip it, continue
and report it separately. In both the batch and individual requested-list mapper,
protein-specific absent/unverifiable parent relationships produce an unmapped
result, with no invented scaffold or length. The explicit external
`unmapped_output` path selects the TSV. It preserves every input column plus
reason, detail, source and checked_at. The report is deduplicated by protein,
atomically replaced and fsynced before the processed-input checkpoint advances.
`processed_proteins = mapped_proteins + unmapped_proteins`; relationship counts
remain separate for one-to-many mappings. Valid relationships remain permanent.
Source/authentication failures, exhausted transport retries, unrecognizable
tables/schema and persistence failures stop with checkpoints; they are not
reported as proof that proteins are absent. The former 11 missing-scaffold
records in dataset 3300007640 motivated this change. The job resumed from 7416
processed proteins using three concurrent batches of 50.
