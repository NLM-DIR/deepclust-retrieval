# IMG/M: current batch mapping and full-contig retrieval

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

## Primary method and canonical procedure

Use the cart-independent **Expanded Gene List → paginated JSON table** route
for requested IMG proteins whose exact native ID and taxon are known.
`map_img_requested_proteins.py --config /absolute/job.json` implements it;
`--resume` continues checkpoints. The verified production configuration uses
`mapping_method=expanded_table`, `mapping_batch_size=50`, `mapping_workers=3`.
This maps relationships; it does not download DNA or change either cart.

Read the [complete current guide](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/img-scaffold-retrieval.md)
and [external configuration example](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/config/img-batch-mapping.example.json).
Local checkout: `/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval`.
Use its `scripts/deepclust/` for new jobs/edits. Detailed current controls,
launch/resume commands, JSON columns and validation live in that guide and in
`source_releases.json` under `img_scaffold_retrieval.py.queries.batch_mapping`.
Individual protein-page lookup and earlier benchmarks are in the guide/PDF
appendix, not the primary bulk procedure.

## Exact requests and inputs

GET `https://img.jgi.doe.gov/cgi-bin/mer/main.cgi` with
`section=MetaGeneTable`, `page=showExpandGeneTable`,
`expand_gene_table=inc_gene_scaf` and repeated URL-encoded
`gene_oid=TAXON assembled NATIVE_PROTEIN_ID` values. Numeric isolate IDs are
submitted directly. Parse the response's actual YUI DataSource and initial
request; GET its `json_proxy.cgi` rows and complete pagination. Keep generated
session/cache parameters private and never hardcode them.

Input TSV: `protein`, `native`, `taxon`, one row per unique protein, with
additional input columns retained. Unknown project/taxon aliases need separate
resolution; do not infer them or trim proteins to invent scaffold IDs. Preserve
original duplicate BLAST rows separately for the later mapping join.
Check exact requested identities, taxon, assembled type, full length and the
actual same-origin scaffold link. No translation, protein-sequence validation
or project-wide gene indexing is performed by this mapping pass.

## Permanent caches and output contract

Common provider mappings:
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/protein_contig_mappings.sqlite`.
Pass `mapping_cache` and `mapping_cache_timeout_seconds` explicitly. Reuse
consistent saved relationships before HTTP; preserve aliases, supported multiple
parents and source evidence. Save every verified requested relationship before
checkpoint advancement. Batch JSONL files are audit exports, never the sole copy.
Table observations do not claim a complete detail-page occurrence enumeration.

Per user instruction, **skip an unmappable protein and report its reason**, then
continue. The explicit `unmapped_output` TSV retains input fields plus reason,
detail, source and checked_at, deduplicated by protein and atomically published
before checkpoint advancement. Status separates processed, mapped and unmapped;
processed equals mapped plus unmapped. Missing relationship metadata is not
proof that a protein was deleted. Authentication, exhausted network/server
retries, malformed tables/schema and persistence failures stop with checkpoints.
The input fingerprint must match on resume; recorded method, batch size and
worker count can change. Each worker owns an HTTP session and cache connection.

Shared full nucleotide records use `IMG_cache/scaffolds/sequences.sqlite` and
`IMG_cache/scaffolds/objects/`. Preserve project files, annotations, inventories,
checksums and full-contig byte locations. Full-record availability is checked
separately from successful protein mapping. Process only requested IDs.

## Authentication and recovery

IMG/MER browser cookies and JGI Data Portal bearer tokens are separate. Use
**tolstoy@nih.gov** for this user's JGI/Globus identity and notifications.
Private inputs: `IMG_cache/credentials/img-session.curl` and
`IMG_cache/credentials/img_browser.cookies`. Never expose their contents.
The deployed importer is
`/home/tolstoy/LOGAN.dir/scripts/deepclust/img_chrome_session.py`, invoked with
explicit `--input`, `--output`, `--origin https://img.jgi.doe.gov` and `--replace`
using the repository Python environment. It parses copied cURL as inert text;
never execute the copied request. Copy as cURL lacks original expiry attributes;
no fixed session lifetime is established. Resume with new worker sessions after
jar renewal; replacing the file does not refresh existing in-memory sessions.

Read retries use externally configured delays (the tested job uses 30/60/120 s).
Cart mutations require exact membership reconciliation before repeating an
uncertain submission. See [restoration diagnostics](restoration-diagnostics.md)
for JGI staging failures; retain accepted provider request IDs and distinguish
provider capacity/maintenance from local disk or authentication. Do not delete
local cache contents to repair a provider-side failure.

## After mapping and verified boundaries

Reuse full source records first. `prepare_img_scaffold_cart.py` can use the saved
relationships to prepare an explicitly scoped selection;
`download_img_scaffold_cart.py` consumes a frozen snapshot. Cart capacity is
25,000 IDs; the tested immediate DNA export limit is ten per request, with three
concurrent exports verified. These are DNA limits, not the protein batch size.
Save full FASTA IDs, lengths and checksums before authorized cart cleanup.
The batch mapper does not create a Gene Cart or all-project gene index.

For an explicitly requested maximum-size cart workflow, use
`run_img_scaffold_downloads.py --config /absolute/job.json`, first with
`--plan-only`, then under nohup without that flag. The external config example
is `config/img-scaffold-downloads.example.json`; the guide documents every stage.
The input is a frozen unique taxon/scaffold JSON list with official lengths and
exact selection strings. Cache planning imports compatible whole records into
the shared cache and freezes a missing-list checksum. Rotate explicitly configured carts,
verify membership, export with configured workers, validate/cache all DNA, then
verify removal before loading the next batch. Never mix a user's unrelated cart
entries into a download. Common cart and job locks prevent competing controllers.
The earlier November 11 instruction reduced carts to 1,000, but the user then
explicitly switched to direct ten-scaffold exports with three parallel requests.
The cart controller is stopped. Preserve
its 550 verified contigs in the shared cache; do not download them again.
Do not fill a cart beyond 1,000 even though IMG advertises 25,000 capacity.
Use a new frozen job for a changed cart target and refreshed cache-exclusion queue.

Scaffold Search History Cart counts saved-search history lines, not scaffolds.
Actual scaffold membership is at `section=ScaffoldCart&page=index`. A lightweight
count is available at `section=WorkspaceScafSet&page=home` in the explicit
"You have N Scaffold(s) in your cart" text. A streaming page's header may be old.
Statistics/depth/lineage progress is cart display work, not DNA delivery.
When explicitly clearing a large cart, use known selections in disjoint chunks
of at most 5,000; verify membership/count after uncertain mutation responses.
The 25,000-selection delete returned HTTP 200 without confirmed removal; smaller
chunks reduced the count to zero. Do not infer a service parameter limit from
this observation. Verify the actual empty cart before loading new scaffolds.

Recognize IMG's HTTP-200 `window.open` redirect to official JGI OpenID sign-in as
`browser_auth_required`; do not follow it, execute JavaScript, or log its session
state/challenge. Import newly saved Copy-as-cURL text into the private cookie
jar without executing it; instantiate new HTTP sessions. No fixed lifetime is known.

The current `run_img_mapped_downloads.py` direct-export runner is explicitly
authorized for ten-scaffold HTTP requests and three parallel requests. Its official-mapping manifest is fingerprinted; IDs,
full lengths, export type and returned FASTA are checked. Explicit external
`export_request_fields` send a normal full-scaffold POST without cart rendering;
`selection_source=official_mapping` and `clear_downloaded_entries=false` are
required. The verified ten-scaffold probe bypassed a stalled cart page.
Do not silently switch back to cart loading or change the requested concurrency.

No documented Scaffold Cart-to-Globus route was found in current official help.
Globus staging uses Data Portal file IDs. The current cart export remains HTTPS.

Resume the same semantic config; upload chunk size may change, with every
resume config audited. Cart capacity is distinct from upload chunk size. Treat
truncated HTTP-200 Loading pages as service failures, never as empty-cart
proof. Use the external total request deadline for progress-streaming cart
responses; it requires a main thread or isolated export process. A 25,000-ID
single-file upload is not established: the live probe failed with truncated
Loading HTML, while a 100-ID upload passed. The user subsequently requested
one file containing up to 5,000 IDs per cart; that target was superseded by
1,000 IDs on November 11 after cart-page retries exhausted the 90-second
deadline. Set both `cart_capacity` and `cart_upload_size` to 1,000. The November 11 full-file probe returned truncated Loading HTML
after 64.88 seconds, and the immediate membership check remained at 2,900
of the intended 5,000 entries. A submitted file is not proof of an accepted
upload. Reconcile delayed server changes before retrying only missing IDs;
do not silently revert to 100-ID chunks. Verified DNA can replay cleanup without refilling the
cart. All authentication/schema/exhausted-network errors stop with checkpoints.
Read the active child status path from root `status.json`; do not report planned
counts as completed retrievals. Final aggregate covers every requested scaffold.

The route was discovered in historical public IMG-ProPortal source, commit
`a913052644cfffa5ddc8ec93d6ce1b65e65e4040` (2018-04-25), then verified live.
Old `.sdb`/ZIP paths describe internal server files, not public downloads or proof
of today's architecture. Live 50- and 150-protein tests covered 15 and 44 datasets,
respectively, with exact agreement to saved individual mappings. Timing/results,
receipt hashes and failure checks belong in the single project evidence JSON
and canonical PDF, not growing progress logs here. Do not promise provider limits
or a long-run rate from those small samples.

## Plotting saved scaffold lengths

Official batch mapping retains `ScaffoldLength` as `length`; it is available
before downloading DNA. Use `plot_img_scaffold_lengths.py` with the external
`config/img-scaffold-lengths.example.json` template to plot an explicit frozen
scaffold list. Count exact taxon/scaffold pairs once, reject conflicting lengths,
and keep mapping-derived lengths separate from completed DNA retrieval counts.
Input/PNG hashes, bin counts and statistics belong in the common evidence JSON.

## Active cart job status entry point

Current cart-based job (started 2026-11-10 23:24 EST):
`IMG_cache/scaffolds/jobs/mapped_73420_cart5000_restart_20261110`.
Read root `status.json`, then its active `transfer_status` for DNA counts;
cart filling is not DNA download progress. `queue_plan.json` contains the frozen
2257-cache / 69824-missing split. Common mappings and sequences remain in the
provider-wide databases, independent of this job. The older direct trial and
large-cart jobs are stopped. Do not resume them when asked for current status.

## Explicit missing-FASTA responses: continue with a persistent list

The user authorized: create a list when FASTA is not found, skip and continue.
Enable `skip_missing_fasta` with an explicit `missing_fasta_report` path. The
common list is `IMG_cache/scaffolds/fasta_not_found.tsv`. Match only configured
literal provider messages under exact requested scaffold headers. Validate and
cache valid records from mixed responses; record missing identities/reasons
before advancing a checkpoint or clearing a processed cart. Report valid DNA,
unavailable records and processed totals separately. Authentication, unexpected
identities, other invalid data and exhausted network errors still stop safely.
Sidecars preserve partial/all-missing outcomes across resume; final FASTA holds
only valid complete scaffolds. Retain the missing list as dated observations;
new inputs recheck availability rather than permanently excluding those IDs.
One taxon can contain both retrievable and missing scaffold records. Do not
label an entire project absent from a per-record `Fasta file not found.` reply.
The root completion must partition its frozen request into DNA and reported
gaps before moving on. Keep cart targets at or below 5,000.

The 1,000-cart replacement job is
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/scaffolds/jobs/mapped_73420_cart1000_20261111`.
Its `transition/status.json` records reconciliation/removal of the old known cart
with an externally configured 600-second request deadline. It launches the new
controller only after actual empty membership is verified. The new input
retains 72,060 original requested scaffolds, excluding 21 unavailable outcomes
verified in the prior completed cart receipts; those prior outcomes remain
reported, and all positive DNA is reused from the common cache. Do not restart
the superseded 5,000-cart job or change its frozen queue.

Current active job:
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/scaffolds/jobs/mapped_73420_direct10x3_remaining_20261111`.
Its root `status.json` points to the active child `transfer_status`. The outer
1,000-record batches are local checkpoints, not carts or HTTP request sizes.
HTTP exports are limited to ten by the external source profile and scheduled
with `download_workers=3`. Both root and child receipts record no browser-cart
reads or mutations. Root totals cover completed local batches; add the active
child counts only when reporting in-progress totals. The 21 unavailable outcomes
from completed prior carts remain excluded and documented separately.

The remaining-only queue excludes 22,656 exact matching common-cache catalogue
entries, whose objects were validated when published, plus the 21 prior gaps.
It freezes 49,404 remaining scaffold IDs. Catalogue exclusion does not claim a
new rehash of the existing objects. Both cached and pending manifests and their
checksums are retained in the active job directory.
