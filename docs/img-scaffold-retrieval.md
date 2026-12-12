# IMG/M: batch protein-to-scaffold mapping and full-contig retrieval

For this installation, configure the [local JGI Parquet export](img-local-metadata.md) in the IMG batch configuration. Exact native protein IDs resolve to IMG taxon and original scaffold IDs; a scaffold ID can be local to IMG. The archived mapping observations include coordinates, strand and release.
The export supplies mappings, not nucleotide sequence: the existing full
scaffold cache and remote IMG retrieval remain the sequence sources.

## Credentials for JGI project files

Sign in at the [JGI Data Portal](https://data.jgi.doe.gov/). Pass the private
OAuth response JSON directly as `--token-file`. The downloader sends only the
`access_token` as a bearer credential. Existing files containing a bare token
or a single `Bearer …` line also work. Keep the credential file outside the
repository with mode 0600. The IMG/M browser cookie jar is separate.

For renewal with a single OAuth file, supply that file to both options:

```sh
python scripts/deepclust/providers/img/jgi_token_refresh.py \
  --state-file "$JGI_OAUTH_FILE" --token-file "$JGI_OAUTH_FILE" --watch
```

The worker saves rotated credentials atomically in JSON format. A bearer-only
file requires a separate OAuth state file for renewal.



## One command for scaffold IDs and lengths

Use `scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only` with the protein list, shared cache,
output path and external configuration. It reuses verified relationships and scans the configured Parquet export for unresolved IDs. For outstanding records it can discover missing taxa and request remote mappings. The IMG configuration's `mapping_workers`
controls the existing parallel expanded-table mapper; `mapping_batch_size`
controls proteins per request batch. The provider window is their product,
so a 50-protein batch with five workers can map 250 proteins concurrently.
Saved positive mappings are reused and new results persist in the common caches.
Stage timings distinguish local taxon lookup, online discovery and mapping.

The main mapping-only driver checkpoints each attempt and retries only transient
failed items, using `mapping_only.batch_retry_delays_seconds` when supplied or
the existing IMG retry configuration. Cached successes remain available. A
SQLite busy/locked result-store write retries the transaction without repeating
HTTP requests. Authentication failures stop further provider requests, while
valid no-match responses and nontransient database errors remain explicit
unresolved outcomes. Exhausted retries are logged with their actual reason.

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


## Project-catalogue lookup for composite identifiers

The configured `catalogue` points to the permanent public GOLD SQLite index.
For `Ga...J...` identifiers, the base Ga project supplies candidate IMG taxa;
the unchanged full native gene ID is sent to the configured gene-detail route.
The page must explicitly identify that gene and the candidate taxon. Only then
is the per-protein taxon cached and the normal expanded-table mapping performed.
Candidates use the configured `mapping_workers`, pacing and bounded retries;
only the coordinator writes taxon observations. An expired login stops discovery.
A candidate failure does not become a negative existence claim; the global Gene
ID search remains a fallback. Conflicting or unreadable alternatives are not
silently reduced to the first candidate. No scaffold ID is inferred from a suffix.

The catalogue retains project names and types for all public projects, not just
hits. Refresh it with `download_img_catalogue.py --root IMG_CACHE --refresh`.
Public spreadsheets and the existing index remain in the configured VAST cache;
the replacement database is built beside the old one and published after success.
Project-type counts and coverage limits are in the IMG topic PDF and canonical
project report. Metadata-only exports distinguish confirmed transcript contigs.

## Online fallback: Expanded Gene List followed by its JSON table

Use `map_img_requested_proteins.py --config /absolute/job.json` for an explicit
list of IMG proteins with known taxon IDs. The verified configuration is **50
proteins per batch and three concurrent batches**. Each worker owns its own HTTP
session and shared-cache connection. This mapping pass changes neither Gene Cart
nor Scaffold Cart and does not download nucleotide sequences.

With `local_metadata_export` configured, this direct mapper first scans the unprocessed input rows. Only rows without a usable result reach its configured fallback. The expanded-table fallback makes two kinds of read-only request:

**First request:** build the expanded protein table from `main.cgi`, repeating
`gene_oid` for every requested protein. Ask only for scaffold information:

```text
section=MetaGeneTable
page=showExpandGeneTable
expand_gene_table=inc_gene_scaf
gene_oid=TAXON assembled NATIVE_PROTEIN_ID_1
gene_oid=TAXON assembled NATIVE_PROTEIN_ID_2
```

**Second request:** parse the returned page's actual YUI `DataSource` URL and
`initialRequest`. Follow its `json_proxy.cgi` request and every page until
`totalRecords` is satisfied. The useful JSON columns are `GeneID`, `TaxonID`,
`Assembled`, `Scaffold`, `ScaffoldLength` and the displayed scaffold link in
`ScaffoldDisp`. Session/cache parameters belong to that generated table; never
hardcode or commit them. The HTML is a bridge to JSON, not one detail page per protein.


The same table supplies **GeneName** (protein/product annotation) and
**GeneNameDisp** (display form). The batch mapper now stores them in the common
mapping SQLite database's `protein_annotations` table, keyed by taxon and native
protein ID, with source, observation time and preserved history. Names are saved
even when a returned protein has no usable scaffold mapping. Cached mapping
results include an `annotation` object. Old mappings remain usable without a name;
missing annotation values do not erase earlier saved names.

`cache_img_protein_names.py --config FILE` imports fingerprinted saved JSON
responses without HTTP. `backfill_img_protein_names.py --config FILE` fills names
for a frozen snapshot of existing cached IMG/IMG-VR identities without changing
parent mappings or sequences. See
[the external backfill configuration](../config/img-protein-name-backfill.example.json).
The user-authorized configuration uses five workers, batches of 50, at least
five seconds between request starts within each worker, and a five-second pause
after each wave. Each worker owns its HTTP session; one coordinator writes the
common cache and checkpoints. Successful batches are retained if a peer fails.
Numeric genes returned with an empty taxon link are skipped and reported as
`taxon_not_returned`, never assigned to a guessed taxon. Transient errors receive
bounded 60/180/600-second retries; authentication/access failures pause the job.
It reuses stored names, checkpoints each batch in one SQLite file, and reports
missing names separately. Restart the same command after renewing cookies.
Raw requests and cached result provenance remain distinct from original-parent
mapping or translated-sequence validation.

Example read-only request, using a private Netscape cookie jar:

```bash
curl -sS -G -b /absolute/private/img_browser.cookies \
  'https://img.jgi.doe.gov/cgi-bin/mer/main.cgi' \
  --data-urlencode 'section=MetaGeneTable' \
  --data-urlencode 'page=showExpandGeneTable' \
  --data-urlencode 'expand_gene_table=inc_gene_scaf' \
  --data-urlencode 'gene_oid=3300004634 assembled Ga0066906_100274462' \
  --data-urlencode 'gene_oid=3300004634 assembled Ga0066906_100928702'
```

This first response is HTML. The script follows the live JSON-table URL
automatically; `curl` by itself does not perform that second request.
Numeric isolate gene IDs are submitted directly, without a metagenome prefix.

## Inputs, configuration and launch

The input is a headered TSV with `protein`, `native` and `taxon` columns, with
one row per unique protein. Preserve all additional source/BLAST columns. Keep
the original duplicate BLAST rows separately and join saved relationships back
to them afterward; this mapping command rejects duplicate protein inputs. `protein` is the original accession; `native`
is the exact IMG identifier; `taxon` is the numeric IMG dataset ID. This method
does not resolve unknown project/taxon aliases or infer scaffold IDs from names.

Start from [the complete external configuration](../config/img-batch-mapping.example.json).
Replace every absolute input, output, credential, source-settings and cache path.
Keep source-interface controls in `scripts/deepclust/source_releases.json`, under
`img_scaffold_retrieval.py.queries.batch_mapping`. The script has no embedded
experiment accessions or cache paths. The Python environment needs the
repository requirements; it does not require a browser driver or JavaScript engine.

```bash
nohup /absolute/repository/.venv/bin/python \
  /absolute/repository/scripts/deepclust/providers/img/map_img_requested_proteins.py \
  --config /absolute/job.json \
  > /absolute/job/worker.log 2>&1 < /dev/null &
```

Resume the same job with `--resume`. Its input fingerprint and non-runtime
configuration must agree. The recorded method, batch size and worker count can
change without restarting the input; each resume configuration is saved.
A group contains up to 150 proteins under the tested 3-by-50 configuration.
`status.json` advances only after mappings, audit rows and the unmapped report
are durable. A replayed group reuses saved results and does not skip input rows.

## Validation, permanent reuse and per-protein failures

Check exact requested IDs, assembled type, matching taxon, positive full scaffold
length, and a same-origin link identifying that scaffold. Preserve one-to-many
links and reject conflicting mappings. A table observation is an authoritative
identifier relationship; it is not protein-sequence equality, translated-CDS
validation, or a complete census of historical occurrences. No translation or
project-wide gene indexing is performed.

Verified relationships are saved in the **common permanent mapping database**
before the job checkpoint advances. The deployed path is
`${IMG_CACHE}/protein_contig_mappings.sqlite`.
Pass it explicitly as `mapping_cache`. A future input list reuses a consistent
saved relationship before making an HTTP request. Batch result files are audit
exports, never the only mapping copy.

A missing/unverifiable mapping is **skipped and reported**, not a reason to stop
all proteins. The explicit `unmapped_output` TSV retains the input columns plus
`reason`, `detail`, `source` and `checked_at`, with one row per protein and safe
replay without duplicates. `processed_proteins = mapped_proteins +
unmapped_proteins`; relationship counts may exceed mapped proteins.

In the checked missing-data case, the batch table displayed `-` for scaffold and
length. An individual IMG page also returned "Cannot find gene" for one example.
The batch report therefore records the observed missing relationship; it does
not assert that every affected protein was deleted. Authentication, exhausted
network/server retries, missing table/schema and persistence failures stop with
checkpoints. They must not be converted into apparent biological absence.

## Authentication

Use the user's legitimate IMG/MER browser session in a private Netscape-format
cookie jar (`cookie_file`, mode 0600). Data Portal bearer tokens are a different
credential. The experimental cURL importer is retired; copied cURL text is not
accepted as a cookie jar and must not be executed. Keep credentials outside Git.
No fixed session lifetime is established. After renewal, resume with new worker
sessions so the replacement jar is actually loaded.

## Measured behavior and provenance

| Live test | Proteins | IMG datasets | Total seconds | Mapping/length agreement |
|---|---:|---:|---:|---:|
| One batch | 24 | Not tabulated | 13.031 | 24/24 |
| One batch | 50 | 15 | 8.746 | 50/50 |
| Three concurrent batches of 50 | 150 | 44 | 13.044 | 150/150 |

These are separate small tests, not a controlled speedup estimate or a promised
service rate. Production uses the same route on a 73,420-protein known-taxon
input. The measured 50/3 settings are not established IMG limits. The earlier
individual-page pass took roughly 30 seconds per 24-protein window during that
run; latency varies with the dataset and provider load.

The route was discovered in public historical source:
[IMG-ProPortal, commit a913052](https://github.com/ialarmedalien/IMG-ProPortal/tree/a913052644cfffa5ddc8ec93d6ce1b65e65e4040/webui.cgi).
The old `main.cgi` launches `main.pl`; `MetaGeneTable` calls grouped metadata
helpers. Old `.sdb`/ZIP paths are server files, not public download URLs. This
2018 source does not establish today's database implementation. The current web
request was independently verified live; it is not a guaranteed public REST API.

Receipts, input/output fingerprints and tests are consolidated in
[data/project-evidence.json](../data/project-evidence.json), under
`IMG_core_batch_mapping_probe_20261110`,
`IMG_production_batch_mapping_upgrade_20261110`,
`IMG_parallel_3x50_mapping_20261110` and `IMG_skip_unmappable_policy_20261110`.

## After mapping: retrieve full contigs

Mapping and DNA download are separate stages. Deduplicate exact parent records
with taxon, scaffold, full length and compatible source version retained. Reuse
existing full records in project caches, prior verified exports and the common
sequence cache before requesting missing DNA. The deployed shared sequence
index is `IMG_cache/scaffolds/sequences.sqlite`; immutable verified FASTAs are
in `IMG_cache/scaffolds/objects/`.

### Direct full-scaffold downloads

Use `run_img_mapped_downloads.py --config /absolute/job.json` with
[the external configuration](../config/img-mapped-downloads.example.json).
The downloader `download_img_scaffolds.py` accepts a frozen manifest of exact
`taxon`, `scaffold`, full `length`, `selection` (`TAXON assembled SCAFFOLD`) and
`genome_name` values. Pin the authoritative mapping manifest and its SHA-256.
Taxon/scaffold pairs must be unique. Paths, credentials, release settings,
request fields and concurrency are explicit external configuration.

Current authorized execution: **ten full scaffolds per HTTP request, three
requests in parallel**. The outer 1,000-record batch size is a local checkpoint,
not a cart. Set `selection_source=official_mapping`,
`clear_downloaded_entries=false`, and explicit `export_request_fields`. The
Scaffold Cart loading, membership-check and removal code has been removed.
No cart GET, upload or cleanup is performed. The literal provider action still
contains `ScaffoldCart` because that is IMG's export endpoint name.

The live Export Data form submits a POST to `main.cgi` with:

```text
section=ScaffoldCart
export_type=fna-scaffold
_section_ScaffoldCart_exportFasta=Export Data
scaffold_oid=TAXON assembled SCAFFOLD
```

Repeat `scaffold_oid` for each requested scaffold, up to ten. Authentication
remains the saved IMG browser session. The configured direct fields avoid
reloading the full cart statistics/depth/lineage page before every request.
Do not infer today's server implementation from the historical public source;
the direct route was verified live against official identifiers and lengths.

Run detached with `nohup` and retain the launch receipt. Root `status.json`
points to the active child `transfer_status`. Root counts cover completed
checkpoint batches; add active-child counts only when reporting progress.
Verified cache objects and completed transfer files are reused on resume.
Inputs/configuration and completion FASTA/report checksums are verified.

The common cache is authoritative across jobs:
`IMG_cache/scaffolds/sequences.sqlite` and immutable objects under
`IMG_cache/scaffolds/objects/`. Positive records must have the exact requested
ID and official full length and pass nucleotide validation. No CDS slicing,
translation or genetic-code inference is performed. A source-file download
and a verified recovered full scaffold are separate completion checkpoints.

Only literal configured `Fasta file not found.` responses under exact expected
FASTA headers are skipped. Preserve valid DNA from mixed responses, record
missing IDs/reasons in the job report and common
`IMG_cache/scaffolds/fasta_not_found.tsv`, and continue. Sidecars make partial
and all-missing outcomes resumable. Final FASTA contains valid complete records
only; DNA plus reported gaps must partition each frozen request. New jobs can
recheck dated availability observations. Authentication failures, unrecognized
IDs, other invalid data and exhausted transient errors stop with checkpoints.
Retries use external delays; total HTTP and isolated-process deadlines prevent
indefinite streaming responses. Do not change concurrency without instruction.

In the completed remaining-only example, the evidence record identifies the
frozen queue, source checksums and validated output.
Its frozen queue has 49,404 scaffolds, with 22,656 exact shared-cache catalogue
matches excluded and 21 earlier explicit missing-file outcomes retained in
prior receipts (72,081 original requested scaffolds in total). Exclusion matches
taxon/scaffold/full length against previously published cache metadata; it
is not a new rehash of every cached object. Both excluded and pending manifests
and their SHA-256 values are retained. The queue completed on
November 11: all 49,404 records (42,271,733 nt), no new missing records. The
original request now has 72,060 positive cached scaffolds and 21 prior explicit
missing-file outcomes. The merged FASTA checksum, IDs, lengths and nucleotide
alphabet were rechecked; protein-level joined export totals are not recomputed.
Historical mapping and retrieval counts
remain in the canonical report and `data/project-evidence.json`.

### Export-format investigation

A paired November 11 probe of the historical `exportFasta_noHeader` action
returned the same HTML-wrapped FASTA as the current action: 36,446 bytes for
one complete 2,578-nt scaffold, with response times of 1.818 and 1.819 seconds.
It is not a verified plain-file shortcut. The production exporter is unchanged.
[Official IMG documentation](https://img.jgi.doe.gov/docs/Saving%20Sharing%20and%20Analyzing%20User%20Defined%20Bins.pdf)
also describes Workspace scaffold-set FASTA export and large-export computational
jobs; current-input performance has not been tested and no job was submitted.
Evidence: `IMG_plain_fasta_probe_and_cart_clear_20261111`.


### Export backend traced in historical source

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

### Globus boundary

JGI documents Globus staging for selected Data Portal file IDs, not an arbitrary
Scaffold Cart sequence export. No documented cart-to-Globus route was found.
See [Data Portal Globus instructions](https://sites.google.com/lbl.gov/data-portal-help/home/faq)
and [IMG carts/workspace help](https://sites.google.com/lbl.gov/imghelp/home/carts-and-workspace).
This does not establish that undocumented internal integration is impossible.

Evidence is consolidated in `IMG_cart5000_restart_20261110`,
`IMG_direct_scaffold_export_20261110`, and the earlier
`IMG_max_cart_download_queue_20261110` records.

## Scaffold-length distribution from saved mappings

The official expanded table includes `ScaffoldLength`, retained as `length` in
saved mappings and scaffold queues. DNA retrieval is not required to obtain it.
`plot_img_scaffold_lengths.py --config /absolute/config.json` reads the frozen
scaffold JSON list, rejects invalid or conflicting lengths, and counts each
exact taxon/scaffold pair once. Use
[the external plotting configuration](../config/img-scaffold-lengths.example.json).
The [PNG](../figures/img/IMG_mapped_scaffold_lengths.png) uses 60 equal-width bins in
log(length) and logarithmic count and length axes, as requested. The full range
is retained, including the sparse long-scaffold tail. It includes all 72,081 mapped
scaffolds, both cached and pending, rather than one count per protein.
Their median is 536 bp, interquartile range 361–936 bp, 99th percentile 3,705 bp,
and full range 150–1,200,893 bp. Total length is 63,629,320 nt. These are lengths
reported by IMG metadata; they are not proof of completed DNA retrieval.
Statistics, bin counts, input and image fingerprints are consolidated under
`IMG_mapped_scaffold_length_distribution_20261110` in the project evidence JSON.

## Appendix: individual protein pages and older exports

For a diagnostic request or a numeric-ID lookup needing taxon discovery, the
individual routes remain available: metagenome `section=MetaGeneDetail`,
`page=metaGeneDetail`, `data_type=assembled`, `taxon_oid` and `gene_oid`; numeric
isolate `section=GeneDetail`, `page=geneDetail`, `gene_oid`. Verify the exact gene
identity and follow its explicit Scaffold Source link. This is separate from the
primary batch mapper; the batch mapper does not silently issue a detail request
for every missing protein. `retrieve_img_online_contigs.py` retains the older
combined detail-page/full-scaffold workflow. Earlier benchmarks and the completed
2,000-protein retrieval are preserved in the PDF's individual-method appendix.

Workspace exports are a separate alternative. The tested 340-scaffold background
export failed inside JGI with missing `Bio/Perl.pm`; successful submission did not
produce DNA. Complete project bundles and compatible source annotations remain
cached and reusable. No cache deletion or whole-project gene indexing is needed
for this batch mapping method.

## Cached project sources and requested-record extraction

Project acquisition and nucleotide retrieval are separate checkpoints.
`ProjectCache.prepare_sources()` verifies the exact compatible GFF/FNA versions;
`unpack_bundle()` materializes source files and returns their selected versions.
Neither operation builds a project-wide gene index. The restoration downloader
and ranked-project worker report cached sources, not recovered proteins.

`retrieve_img_requested_contigs.py --config /absolute/job.json` scans annotations
only for the supplied native protein IDs, then exports complete matching FASTA
records. It supports plain or gzip source objects, including checksum filenames.
The existing `repair_img_project_indexes.py` entry point now uses this requested-ID
extractor; its filename is retained for existing configurations. It reports
unavailable sources and missing scaffolds while preserving every original hit row.

The IMG/VR parent worker supplies the catalogue's original scaffold ID and taxon
directly. It verifies the taxon's cache alias and reads the complete matching
FASTA record; it does not scan gene annotations or translate sequences. Completion
requires all requested protein/taxon/scaffold occurrences, even when one protein
already has another recovered occurrence.

The source-pair manifest pins `project`, `project_key`, `gff_version`, and
`nucleotide_version`. An unavailable project must have an explicit
`unavailable_reason`; an omitted project is a configuration error. Output receipts
include the input fingerprint, source-pair fingerprint, source object checksums,
full-contig checksums and unresolved mapping-row count. Acquisition workers set
`refresh_source_pairs=true` to allow newly restored versions during resume; input
and configuration fingerprints must still match. The latest exact manifest is
retained as `sources.json` beside the export.

`img_cached_sequences.py` contains the shared reader for existing project-cache
sequence offsets. Both batch and older online drivers import this module, so the
current batch route no longer depends on the older driver. Existing cache schemas
and objects remain compatible. The explicit legacy `index` CLI/API remains a
separate cleanup candidate; no acquisition driver calls it.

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
