# IMG/M: current batch mapping and full-contig retrieval

The 2026-12-09 public unrestricted IMG metagenome, metatranscriptome and
combined-assembly metadata export is available under the configured IMG cache.
When `local_metadata_export` is explicitly supplied, the current batch and
metadata-only entry points scan exact requested native protein IDs once, cache
unambiguous original scaffold relationships with source provenance, and retain
existing remote lookup for unresolved mappings. Missing scaffold lengths and
ambiguous taxa do not become complete local mappings. The export contains no DNA
sequences: retain the existing cached and remote full-scaffold sequence route.
See the [export guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/img-local-metadata.md) and [configuration example](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/config/img-retrieval-batch.example.json).

Shared project objects are addressed through `cache.sqlite` and `project_files`;
project-file links are not created. Job inputs, plans, transfer results and logs
live in the configured search output. Do not create links in the cache.

## Explicit actions; no silent changes

The user explicitly requires: **“nothing silent - everything should be explicit.”**
Before acting, state the concrete change, affected files/data/paths and reason.
Use authorization already given; ask before an unspecified choice or any new
proposal, scope, method, parameter, storage location, deletion or fallback.
Announcing a proposal is not approval. Pass inputs, cache/output paths and
settings explicitly; if required configuration is missing, report it rather
than silently selecting a location or behavior. Explain failures and any change
in approach. Afterward, report what actually changed, the checks performed and
what remains unresolved. Never claim a fix based only on updated documentation.

## Confirm proposals before changing the task

**Do not invent requirements or change the user's instructions. Any new proposal
must receive the user's explicit confirmation before implementation. A proposal
is not authorization.** Execute the already authorized scope as stated. Ask
before changing its method, parameters, filtering, data selection or outputs;
do not describe an assistant choice as something the user requested.

## Protein IDs remain unchanged

The user explicitly instructed: **“proteinID never changing”**. Preserve the
exact supplied protein ID across caches, current lookups and historical mapping
files. Match the same ID directly; do not infer renamed IDs, invent an old-to-new
map, or substitute another accession. “Old mapping” means an older mapping file
for the same protein IDs, not an identifier conversion. Identify the actual
file and provider before using it; do not apply an MGnify map to IMG IDs. A
missing mapping does not establish that a protein ID changed or was deleted.

## First rule: user decisions and database storage

The user explicitly requires: **Never decide anything without asking. Never guess.**
Follow choices already authorized; ask before any unspecified choice or change.
**Never create, build, stage, copy or benchmark a database in `/tmp` or another
system temporary directory.** A database is not temporary because it is being
built or tested. Use the explicitly configured VAST location. Ask before choosing
any other non-temporary location. This applies to database files and indexes of
any size. Configure database-test temporary paths explicitly on VAST as well.
Do not use a local-scratch database for a VAST performance comparison.

## Batch-first requirement

Implement and validate for thousands of proteins/scaffolds, not just individual
examples. Group requests by provider and assembly, deduplicate scaffold retrieval,
reuse persistent caches, bound concurrency and preserve per-item progress/errors.
Follow the shared batch-first contract and measure end-to-end batch performance.


## Connection and failure diagnosis

Check the intended live access route first, including authentication response
content. Follow the connection-check rule in the skill; distinguish auth/network,
request-input, parser and genuine no-match failures. For IMG/MER session renewal,
provide https://img.jgi.doe.gov/cgi-bin/mer/main.cgi; for the independent Data
Portal token, provide https://data.jgi.doe.gov/. Do not treat HTTP 200 or a public
metadata response as proof of a valid authenticated scaffold session.

## Cache misses require source lookup

Follow the cache-miss rule in the retrieval skill: continue to the documented
source access scripts when requested mappings, records or lengths are missing
locally. Report a verified source result or actual remote/discovery blocker,
not a cache miss as the final outcome. Save verified new data in common caches.

## Cache naming: check before creating directories

Cache paths must be shared by provider and data type, never named after a search
day, query, model or batch. Put request-specific artifacts in the configured
search output, not the persistent cache. Follow the [cache directory naming
rule](../../deepclust-retrieval/references/batch-protocol.md#cache-directory-names) before creating or moving a directory.

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

## Automatic discovery when the taxon is missing

`retrieve_img_batch.py` can resolve a requested protein still missing its taxon after local lookup
through IMG Gene ID search before invoking the existing expanded-table mapper.
It first checks the authenticated IMG/MER page, submits the documented
`GeneSearch` / `quickSearch` form with `g.gene_oid_list`, and reads all pages of
the returned JSON table. Search field names and query templates are configured
under `img_scaffold_retrieval.py.queries.taxon_discovery` in
`scripts/deepclust/source_releases.json`; batch size comes from the mapping config.

A returned native ID must exactly match the requested ID; the displayed gene
link must identify the same gene, taxon and assembled data on the IMG origin.
Numeric isolate genes use the official genome link for their taxon. Conflicting
or multiple taxa are reported, never resolved by choosing the first result.
Persist the taxon, genome description, protein name and source evidence in
`protein_taxa` / `protein_annotations` in the common mapping database before
scaffold retrieval. Reuse these observations even if a later step fails.
No-match, invalid response, authentication failure and ambiguous taxon are
different outcomes. An old missing-taxon failure must not prevent retry after
successful discovery. The standalone `map_img_requested_proteins.py` still
expects a known numeric taxon; use the all-input driver for automatic discovery.

The client rejects empty/non-numeric taxa before metagenome detail requests and
recognizes HTTP-200 pages containing IMG's embedded software error. Neither is
reported as protein deletion or a missing scaffold. The validation procedures
and full test inventory are in `docs/img-retrieval-validation.md` and
`reports/img-retrieval-validation.pdf`.

## Primary method and canonical procedure

The main `scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only` driver checkpoints each batch
attempt and retries only transient failures. Set
`mapping_only.batch_retry_delays_seconds` explicitly to override the provider's
existing configured retry delays. Successful relationships persist before waits;
authentication failures stop further provider requests, and a valid no-match is
reported without a retry loop. SQLite busy/locked result writes retry only the
transaction. Other operational errors retain their symbolic code. A historical
generic `OperationalError` alone does not prove database locking.

Model-length plotting accepts a completed mapping report with unresolved inputs
and plots only verified positive lengths. Missing proteins remain counted and
reported; they do not abort every model's figure.

Use the configured 2026-12-09 JGI Parquet export for local protein-to-scaffold mapping. See the [installed export guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/img-local-metadata.md) for exact keys, taxon conflicts, missing lengths, cache provenance and examples. The shared sequence cache and remote full-scaffold export supply DNA.

For unresolved mappings use the cart-independent **Expanded Gene List → paginated JSON table** route
for requested IMG proteins whose exact native ID and taxon are known.
`map_img_requested_proteins.py --config /absolute/job.json` implements it;
`--resume` continues checkpoints. The verified production configuration uses
`mapping_method=expanded_table`, `mapping_batch_size=50`, `mapping_workers=3`.
This maps relationships; it does not download DNA or change either cart.

Read the [complete current guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/img-scaffold-retrieval.md)
and [external configuration example](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/config/img-batch-mapping.example.json).
Use the configured repository checkout (`REPOSITORY`).
Use its `scripts/deepclust/` for new jobs/edits. Detailed current controls,
launch/resume commands, JSON columns and validation live in that guide and in
`source_releases.json` under `img_scaffold_retrieval.py.queries.batch_mapping`.
Individual protein-page lookup and earlier benchmarks are in the guide/PDF
appendix, not the primary bulk procedure.

## Exact requests and inputs

`taxon_not_in_official_catalogues` means the implemented local alias/GOLD lookup
did not resolve the requested ID; it does not establish deletion from JGI.
Legacy `loc_...`, JGI and compound Ga/J labels require an official crosswalk.
An apparent GOLD prefix is a candidate only; never trim a suffix and promote
the result to a verified taxon assignment. For known-taxon mapping failures,
check compatible annotation availability separately from already cached FASTA.
Requesting only the exact GFF can avoid redownloading a project bundle. Scan only
the supplied protein IDs. IMG browser authentication and public Data Portal
inventory availability are independent. The cleaned-set analysis and live file
states are preserved in `Shared_search_first_three_gap_analysis_20261112`.

Project acquisition is source-only: `ProjectCache.prepare_sources()` and
`unpack_bundle()` must not call whole-project gene indexing. The ranked and
restoration workers cache verified files. The retained
`repair_img_project_indexes.py` filename now routes to requested-ID extraction;
do not interpret `sources_cached` as a recovered-protein count. IMG/VR host
extraction uses known original scaffold IDs plus verified taxon aliases and
reports missing occurrences individually. Read the guide's **Cached project
sources and requested-record extraction** section for manifest and resume rules.
The shared project-cache sequence reader is `img_cached_sequences.py`, not the
older online driver. Existing source objects and indexes remain readable.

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
`${IMG_CACHE}/protein_contig_mappings.sqlite`.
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
The maintained IMG client accepts a private Netscape-format cookie jar through
`cookie_file`; it does not import copied cURL text. The experimental importer
was retired. Keep the cookie jar at mode 0600, outside Git. A copied request
must not be executed. No fixed session lifetime is established. Resume with
new worker sessions after renewal; replacing the file does not refresh existing
in-memory sessions.

Read retries use externally configured delays (the tested job uses 30/60/120 s).
Cart mutations require exact membership reconciliation before repeating an
uncertain submission. See [restoration diagnostics](restoration-diagnostics.md)
for JGI staging failures; retain accepted provider request IDs and distinguish
provider capacity/maintenance from local disk or authentication. Do not delete
local cache contents to repair a provider-side failure.

## Direct full-scaffold retrieval

Current authorized route: `run_img_mapped_downloads.py` with external
`config/img-mapped-downloads.example.json`; ten scaffolds per HTTP request and
three concurrent requests. The direct worker is `download_img_scaffolds.py`.
The Scaffold Cart loading, membership and cleanup implementations have been
removed. Do not reconstruct cart state for this task. The protocol's export
action and the backwards-compatible source-profile key still contain
`ScaffoldCart`/`scaffold_cart`; these identify the provider endpoint, not cart use.

Require `selection_source=official_mapping`, a fingerprinted mapping manifest,
explicit `export_request_fields`, and `clear_downloaded_entries=false`. Exact
taxon/scaffold IDs and official full lengths are validated before accepting
nucleotides. Cache valid full records in the permanent sequence store before
advancing checkpoints. Do not slice CDSs or perform translation without request.
Transient reads/exports use bounded delayed retries and configured HTTP/process
deadlines; authentication or exhausted/invalid-data failures stop safely.

The browser Cart Export Data button submits a POST to `main.cgi` using
`section=ScaffoldCart`, `export_type=fna-scaffold`,
`_section_ScaffoldCart_exportFasta=Export Data`, and repeated
`scaffold_oid=TAXON assembled SCAFFOLD` selections. The direct exporter sends
these verified fields without GETs, uploads, rendering or cart cleanup. The
live form and prior exact ten-record probe support this route; historical
IMG-ProPortal source is diagnostic context, not today's server implementation.
No documented arbitrary scaffold-export-to-Globus route was found; Data Portal
Globus staging refers to provider file IDs.

## Queue completion and status interpretation

Read the configured queue's `status.json`, `completion.json` and validation
receipt. The consolidated evidence identifies the completed example. Root
counts cover completed checkpoint batches; add active-child progress only once.
The outer 1,000-record batches are local checkpoints, not carts or HTTP sizes.
Do not resume superseded cart jobs when asked for current status.

The queue freezes 49,404 remaining scaffold IDs. It excludes 22,656 exact
matching common-cache catalogue entries, whose objects were checked when
published, and 21 earlier explicit unavailable outcomes. These partition the
72,081 original requested IDs. Catalogue exclusion does not claim a new rehash
of existing objects. Cached and pending manifests/checksums and prior receipts
are retained. All cached contigs remain available across jobs.

The direct-export queue completed on 2026-11-11: all
49,404 queued scaffolds were recovered, totaling 42,271,733 nt, with
zero new unavailable records. Together with 22,656 previously cached
scaffolds, the original 72,081-scaffold request then had 72,060 positive
recoveries (99.97%) and 21 previously reported missing-FASTA outcomes.
The merged queue FASTA was independently rechecked for its SHA-256, exact unique
IDs, official full lengths and valid nucleotides; all 72,060 positive ID/length
keys are present in the shared sequence catalogue. Older baseline objects were
not all rehashed in this completion audit. This is a scaffold-cache result;
provider-wide protein counts have not been recomputed through a new joined
export. Evidence: `IMG_direct10x3_completed_20261111`.

## Missing FASTA and resumability

Enable `skip_missing_fasta` with explicit common `missing_fasta_report`:
`IMG_cache/scaffolds/fasta_not_found.tsv`. Match only literal configured
`Fasta file not found.` responses under exact requested headers. Validate/cache
positive DNA from mixed responses and durably report missing IDs/reasons before
checkpoint advancement. Sidecars preserve partial and all-missing outcomes.
Report positive recoveries, unavailable records and processed totals separately.
Final FASTA holds only valid complete scaffolds; positives and gaps must account
for every frozen input. Authentication, unexpected IDs, other invalid data and
exhausted network retries still stop. Reports are dated observations; a future
job can recheck availability. Do not label an entire project unavailable because
one scaffold file is missing.

## Plotting saved scaffold lengths

Official batch mapping retains `ScaffoldLength` as `length`; it is available
before downloading DNA. Use `plot_img_scaffold_lengths.py` with the external
`config/img-scaffold-lengths.example.json` template to plot an explicit frozen
scaffold list. Count exact taxon/scaffold pairs once, reject conflicting lengths,
and keep mapping-derived lengths separate from completed DNA retrieval counts.
Input/PNG hashes, bin counts and statistics belong in the common evidence JSON.

## Export-format probe and final cart cleanup

A November 11 paired live probe compared `_section_ScaffoldCart_exportFasta`
and the historical `_section_ScaffoldCart_exportFasta_noHeader` action for
3300017774 / Ga0181358_1021439. Both returned HTML with one FASTA preformatted
block: 36,446 response bytes, the same complete 2,578-nt sequence/checksum,
and 1.819 versus 1.818 seconds. The noHeader suffix is not a verified plain-file
shortcut on the current service; this one pair does not establish general speed.
No production request fields or concurrency changed. The user then explicitly
requested cart cleanup; 1,000 actual entries were removed via the live normal
Remove Selected form and fresh membership was verified empty. This was a
one-time requested cleanup, not restoration of the removed cart workflow.
The direct worker and cached DNA were unchanged.

Official IMG bin-export documentation also describes Workspace scaffold-set
FASTA export and computational jobs for large FASTA exports:
https://img.jgi.doe.gov/docs/Saving%20Sharing%20and%20Analyzing%20User%20Defined%20Bins.pdf
This route has not been benchmarked for the current input; no Workspace set/job
was created. Keep provider capability claims separate from verified throughput.

## Export backend traced in historical source

Pinned source: IMG-ProPortal `a913052644cfffa5ddc8ec93d6ce1b65e65e4040`
(2018-04-25). `main.cgi` is a shell wrapper for `main.pl`, which dispatches by
section. The relevant metagenome sequence route is:

```text
ScaffoldCart::exportFasta -> fastaFileForScaffolds
 -> SequenceExportUtil::getFastaFileForScaffolds
 -> MetaUtil::getScaffoldFna
 -> SQLite scaffold_fna lookup, or ZIP-member fallback
```

`getSelectedCartOids` reads repeated request parameters. The backend maps the
scaffold to a partition using `<mer_data_dir>/<taxon>/assembled/taxon_hash.txt`,
opens `fna/fna_<partition>.sdb` (or unpartitioned `fna.sdb`), and executes
`SELECT scaffold_oid, fna FROM scaffold_fna WHERE scaffold_oid = ?`.
`WebDB::sdbLogin` confirms a local SQLite DBI connection. The fallback extracts
the matching member from an internal ZIP. Isolate scaffolds instead use a
relational metadata lookup and indexed `taxon.lin.fna` reads. These are server
filesystem/database operations, not additional HTTP queries. The source does
not establish that the SQLite/ZIP files are publicly downloadable, or that the
current production backend still uses this architecture.

The bulk `getAllMetaGeneFna` helper groups DNA retrieval with SQL `IN` queries,
but then slices gene/CDS sequences. Do not substitute that output for full
contigs. `MetaDetail::downloadTaxonFnaFile` has a function body but its dispatch
is explicitly disabled in this source; it is not evidence of an enabled route.

An alternate public display handler from the source was tested read-only:
`section=MetaScaffoldGraph&page=metaScaffoldDna`, with explicit taxon,
`data_type=assembled`, scaffold ID and full `start_coord=1` / `end_coord=2578`.
For 3300017774 / Ga0181358_1021439 it returned the same complete 2,578-nt sequence
and SHA-256 as the verified export, displayed in a nested textarea. Its two
responses took 4.141 and 4.116 seconds and still contained HTML. This single
example does not establish a faster bulk route. The existing flat-pre FASTA
parser does not join the outer header and nested textarea; the diagnostic
validated this display with explicit textarea extraction, length and equality
checks only. No translation, production code, worker count or cache mapping
changed. Full source hashes, query and results are retained in the common
evidence record `IMG_export_backend_source_trace_20261111`.

## View several scaffolds in one browser URL

The read-only `main.cgi?section=ScaffoldDetail&page=selectedScaffolds` handler
accepts `scaffold_oids` as one URL-encoded, comma-separated list of
`TAXON assembled SCAFFOLD` values. A live 21-scaffold check returned exactly all
21 requested taxon/scaffold detail links and did not alter the cart. Use this
route for a single inspection link; it is not the ten-record FASTA exporter.

## Diagnose selective missing-FASTA records

A missing export is not evidence that an entire project or login is unavailable.
On November 11, fresh exact-ID exports of the 21 remaining requested scaffolds
all returned the explicit missing-FASTA message, while four control scaffolds
from the same three taxa downloaded correctly. One missing and one successful
detail page per taxon retained exact scaffold identity, original scaffold name,
full length and gene counts. Independent MetaScaffoldGraph full-range DNA
requests returned an empty textarea for the three missing examples and complete
matching DNA for the controls. Thus a selective provider metadata/sequence lookup
inconsistency is established; a missing SQLite row/shard or stale index remains
an inference, not a demonstrated cause without server-side evidence.

Submitting the original scaffold names from detail metadata also failed for
working controls, so that direct-export route is not a verified original-ID
alias resolver. The 21 exact taxon/original-scaffold keys had no match in the
pinned complete IMG/VR nucleotide catalogue. ProjectCache had no compatible
local source assemblies for these projects. Fresh public `img_file_list` query
inventories are now retained permanently in `IMG_cache/projects/IMG_<taxon>/`
and registered with aliases in `IMG_cache/cache.sqlite`.

The Data Portal lists the three original assembled nucleotide FASTAs RESTORED,
2,210,567,051 bytes total. One `.a.fna` alias is PURGED while its identical-size,
identical-MD5 `<submission>.assembled.fna` alias is RESTORED; preserve file-ID
status separately from content identity. Do not insist on a whole annotation
bundle when a matching original assembled FNA exists. These inventory states do
not verify actual transfer access or presence of all 21 records inside the
assemblies. No full assembly download/restoration was started for this diagnosis.
Full filenames, IDs, sizes, MD5s, probes and limits are in the one evidence JSON
under `IMG_missing_fasta_diagnosis_20261111`.

## Recover exact missing scaffolds from original project FASTAs

When explicitly authorized, use `scripts/deepclust/providers/img/recover_img_project_scaffolds.py
--config /absolute/job.json`. Keep source file IDs, official sizes/MD5s, cache
paths, credentials, concurrency and retry delays in that external configuration.
The driver resolves exact canonical/original scaffold IDs and expected lengths
from official detail pages, saves them permanently under
`IMG_cache/scaffolds/metadata/`, and reuses checksum-verified whole-project FNA
objects from `cache.sqlite`. It scans each source once and retains offsets only
for requested records; it builds no full-project gene or contig index. It accepts
only exact official ID matches, complete expected lengths and valid nucleotide
symbols; ambiguous/duplicate matches stop. Publish full DNA into the common
sequence cache. No translation or protein-sequence validation is performed.

The November 11 authorized recovery of 21 scaffolds in three projects stopped
with HTTP 401 before any source assembly was downloaded. All 21 original-ID
mappings are saved. The three RESTORED files total 2,210,567,051 bytes. The job is
`${PROJECT_RECOVERY_OUTPUT}/`; it records
status and original request fingerprints. Resume with the same configuration
only after credential renewal. Changed configuration is rejected; a resumed code
fingerprint is appended without replacing the original request receipt.

Access and refresh credentials saved on November 9 were both expired at the
attempt. An expired refresh token cannot renew itself. A fresh IMG browser
cookie does not authenticate Data Portal downloads. Accept a renewed Data Portal
response/token for tolstoy@nih.gov, use the existing documented OAuth import and
refresh procedure, and preserve already cached metadata. Do not retry 401/403
blindly or interpret RESTORED inventory status as successful transfer access.

## Automatic all-input workflow (November 11)

Use `scripts/deepclust/providers/img/retrieve_img_batch.py --config /absolute/job.json` for an
explicit IMG protein/hit table. The production configuration is under
`${IMG_EXPORT_OUTPUT}/`. It preserves input columns,
duplicates and supported one-to-many mappings. It validates/imports earlier full
IMG/IMG-VR exports into the common scaffold cache, resolves official cached taxon
identities, maps known-taxon proteins in batches of 50 with three workers, checks
scaffold and indexed-project caches, exports ten scaffolds per request with three
workers, and scans available source FASTAs for remaining exact requested IDs.
It never guesses a taxon or parent, translates DNA, or indexes all project genes.

Individual mapping/download failures receive explicit reasons and do not discard
other results. Browser authentication failure prevents further remote requests
while cache/report work continues. Restart with the same input/configuration;
completed imports/downloads are reused. `retry_unresolved` controls reattempting
previous mapping failures. Configuration changes require a new output directory.
Reports cover every input row: protein_to_contig.tsv, unresolved.tsv,
full_contigs.fna and completion.json. A recovered-protein count means at least one
verified full original scaffold; additional unresolved occurrences remain in the
report. No assertion of exhaustive official occurrence enumeration is made.
New tape-restoration submissions and arbitrary remote assembly selection are
outside this driver; missing source/taxon relationships remain explicit.

The three-project original-FASTA recovery succeeded after importing
the renewed login response into live OAuth/token state. All three complete FASTAs
(2,210,567,051 bytes) remain in the shared project cache. All 21 requested original
scaffolds (17,193 nt) passed full-length/ID/checksum checks and are in the scaffold
cache. That completed the 72,081-scaffold queue; it did not imply all 109,599 IMG
proteins were resolved. The subsequent audit found 100,163 full-scaffold proteins,
three viral-only proteins and 9,433 without a recovered nucleotide record; the
new all-input run will replace this availability audit with a consolidated export.


## Automatic login-response activation (2026-11-12)

`jgi_token_refresh.py --watch --import-response` now watches the existing private
login-response upload continuously. Use `--expected-email tolstoy@nih.gov`.
It activates valid new responses, preserves rotated credentials against stale
uploads, and remains alive waiting for a new authorized login after renewal is
rejected. The deployment launch receipt is
`the configured credential-watcher launch receipt`; status events are in
`IMG_cache/credentials/renewal.log`. No secrets belong in this memo or Git.
See restoration diagnostics for the operational procedure and limits.

The same retry acquired the exact ready GFFs for Ga0070751 and Ga0070752
(500,894,527 bytes total) and recovered nine of the 14 requested known-taxon
mapping failures as full contigs. Mappings and sequences are now verified in the
common caches. Ga0075460's five targets have a GFF fallback in 77580.assembled.gff, file ID
56a30fe90d878559e286c07c. Authenticated capacity was zero and request history had
no entry for this file, so no restoration submission was made. See consolidated
evidence `IMG_requested_annotation_followup_20261112` for receipts and hashes.


For missing-scaffold report rebuilds, `audit_shared_hit_retrieval.py` can recheck
unresolved IMG exports against `img_shared_cache.mapping_database` and
`img_shared_cache.sequence_database`. It batches exact verified protein lookups
through the protein index and validates cached FASTA identity, length, alphabet,
object hash and sequence hash before counting a recovery. Supply the latest
requested-only table in `img_diagnostic_tables` to update unresolved reasons.
`missing_proteins` writes the compressed per-protein missing-full-record list;
read-only recoveries remain missing full scaffolds. Keep the exact shared-search
scope and snapshot fingerprints in the consolidated evidence/report.


After the initial authentication failure, the November 12 18:50 browser upload
contained multiple copied cURL commands. Parse these as inert text, select only
the single verified IMG main.cgi request, and import its cookies; never execute
the copied shell text. The renewed batch request returned HTTP 200 but
all five Ga0075460 targets still lacked valid scaffold IDs. Individual pages
explicitly returned Cannot find gene. This is not evidence of absence from the
archived annotation. Keep raw HTML/cookies private.

A direct GET of the GFF returned HTTP 409 requiring tape restoration. Its fresh
inventory status was PURGED and authenticated staging capacity remained zero.
No restoration POST was made, so there is no accepted request or tape-waiting
claim. Evidence: IMG_five_authenticated_retry_and_GFF_20261112. GFF acquisition
remains a fallback when the online relationship is unavailable; Data Portal
OAuth and IMG browser authentication remain separate.

The scripts/deepclust/retrieval/retrieve_nucleotides.py can dispatch an ID list through retrieve_img_batch
using an explicit provider configuration and common caches. It also optionally
imports verified whole IMG/VR records before mapping/downloading missing parents.
It does not start whole-project acquisition or create a full-project gene index.

## Protein names in mapping responses (2026-11-13)

GeneName and GeneNameDisp are returned by the existing expanded table. The
production batch mapper now persists official names in protein_annotations in
IMG_cache/protein_contig_mappings.sqlite, independently of scaffold availability.
Use MappingCache.annotation(taxon,native); lookup also includes annotation when
present. Preserve provenance and history, isolate taxa with the same native ID,
and never replace names with empty values. This does not change parent mappings.

Saved official response JSON can be imported by cache_img_protein_names.py with
explicit source settings, file hashes, observation dates/bases and cache path.
The user explicitly requested all cached proteins' names at a non-aggressive rate.
Use backfill_img_protein_names.py and the external example config: five isolated
worker processes, 50 proteins/batch, five-second request spacing within each
worker and five-second pauses between waves;
60/180/600-second retries for transient errors. Authentication/access failures
pause, while missing annotations are checkpointed and skipped. Renew browser
cookies and rerun the same command to resume. A frozen task table and sanitized
request log avoid files per protein. The job must not update scaffold identities
or retrieve nucleotide files. Keep its queue and checkpoints under the
configured catalogue output directory, recorded in the launch receipt.

The guide documents the current implementation; the live field-discovery probe
is IMG_mapping_protein_names_probe_20261113 in the consolidated evidence.

On November 13 the user authorized five parallel name batches of 50. Each
worker retains five-second request pacing; waves retain a five-second pause.
Only the coordinator writes SQLite. A numeric gene with an empty returned taxon
is reported as taxon_not_returned; no taxon or name is guessed. Successful
batches are checkpointed even when another batch fails authentication.


## Metadata-only batch entry point

`scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only` uses exact protein-ID taxon discovery
and the expanded table to return scaffold IDs and full lengths. It reuses the
permanent IMG mapping cache; it does not read/download sequence objects, invoke
FASTA export or use a browser cart. Taxon lookup queries the provider/protein
index for requested IDs instead of scanning all cached relationships per batch.
Authentication and missing-parent failures remain distinct. General command,
configuration and supported-provider limits are in `docs/workflow.md`.

The same entry point uses `ParallelBatchMapper`, including when only one worker
is configured. The provider window is `mapping_batch_size * mapping_workers`,
so configuring several workers actually feeds several concurrent batches.
Keep both controls in the IMG JSON configuration. Taxon discovery is internal;
no preparatory taxon-lookup command is required. Stage timings separate local
taxon resolution, online taxon discovery and scaffold mapping.

Do not add SQL `DISTINCT` to the local relationship-to-taxon query. Taxa are
already collected in a set. On the shared cache, `DISTINCT` made SQLite prefer
the native/taxon index and scan all provider relationships per protein; removing
it uses the existing provider/protein index without another index or database.

Taxon discovery in both batch entry points isolates each configured search batch.
Unreadable/incomplete tables use the external retry delays before being reported
as failures; successful batches persist and later batches continue. An exhausted
search batch must not mark unattempted proteins as missing or give them that
batch's parser error. Authentication failure stops subsequent discovery. Keep
strict identifier/link validation: a successful HTTP status alone is not a valid
table, and malformed identities are never promoted to official mappings.

Global Gene ID search is not an exhaustive existence check. Five
`Ga0006571J49611` / `Ga0006573J49613` / `Ga0006574J49614` /
`Ga0006575J49615` proteins omitted by that search were verified on their exact
gene-detail pages in four accessible metatranscriptome projects. For composite
Ga/J identifiers, a matching base GOLD analysis may supply a candidate taxon;
verify the exact unchanged native gene ID and returned taxon on IMG before
caching any relationship. Do not equate a global-search miss with deletion or
silently strip the J suffix from a protein ID. This candidate-detail fallback
is now an automatic stage of both batch entry points, using the configured
parallel workers and permanent catalogue. Verified evidence retains project name
and analysis type; metadata-only exports label confirmed metatranscriptome
records as transcript contigs. All six tested composite IDs subsequently mapped
to five official scaffolds. Do not infer nucleotide-download completion from
those metadata results.
The genome fields, direct URLs and proof are in evidence record
`IMG_Gemini_AL1_mapping_and_daily_lengths_20261116`.


## Storage planning requirement

Before large transfers, extraction or indexes, apply the shared batch contract's
Storage review before large operations. Reuse permanent sources and existing
indexes, estimate retained and peak temporary bytes, prefer streaming, and avoid
copying metadata fields or full sequence files merely for lookup convenience.
Capture planned versus actual storage in the run receipt and consolidated evidence.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.


## Whole-project scaffold-length statistics

Before downloading entire assemblies solely for a length histogram, check the
IMG `TaxonDetail` statistics tab and `MetaDetail&page=seqLengthScaffoldDist`
with the exact `taxon_oid`. The existing browser session can retrieve these.
`img_project_statistics.py` validates the taxon, complete scaffold count, bases
and native histogram bins; `plot_img_project_lengths.py` plots their saved counts.
Use explicit external project/config paths. All four tested AR20 RNA/DNA projects
have native-bin counts equal to the full assembled-scaffold count. These are only
ten coarse bins, with project-specific boundaries. Do not interpolate lengths,
claim medians or rebin them as if exact per-scaffold lengths were available.
Mean = total bases / scaffold count. These statistics do not prove FASTA access.
The authenticated Data Portal route and tape staging remain independent.

For model-selected length distributions, `plot_img_model_lengths.py` streams the
completed full hit table once, maps the combined requested protein list with
`scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only`, reuses permanent caches, and counts each
unique protein/scaffold relationship per model. Reuse the MGnify plotting style;
project-wide and hit-selected distributions have different denominators.

## Verified browser credential activation

A newly supplied Copy-as-cURL request may be newer than the private Netscape cookie jar. Check both file modification times without printing credentials. The client reads the jar only when constructing a session; it does not ingest the copied request. In the verified one-time activation, copied Cookie values were parsed as data, restricted to the IMG HTTPS host, saved with mode 0600, and checked using a fresh ImgWeb client. Never execute copied request text. The renewed session then completed all 407 requested IMG scaffold mappings. A Data Portal token cannot renew this browser route. This administrative activation is not an installed reusable importer or an expiry-duration guarantee.

## Nucleotide cache storage

Project and selected-scaffold sequence objects are stored in BGZF. Keep project/length/gene mappings during eviction. Pass a private full JGI OAuth response directly as the token file for downloads. Only its access token is sent. The Data Portal browser URL is https://data.jgi.doe.gov/.
