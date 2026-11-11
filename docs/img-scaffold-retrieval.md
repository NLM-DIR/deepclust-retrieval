# IMG/M: batch protein-to-scaffold mapping and full-contig retrieval

## Current method: Expanded Gene List followed by its JSON table

Use `map_img_requested_proteins.py --config /absolute/job.json` for an explicit
list of IMG proteins with known taxon IDs. The verified configuration is **50
proteins per batch and three concurrent batches**. Each worker owns its own HTTP
session and shared-cache connection. This mapping pass changes neither Gene Cart
nor Scaffold Cart and does not download nucleotide sequences.

The method makes two kinds of read-only request:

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
  /absolute/repository/scripts/deepclust/map_img_requested_proteins.py \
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
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/protein_contig_mappings.sqlite`.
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

Use the user's legitimate IMG/MER browser cookies. Data Portal bearer tokens
are a different credential. Keep credentials private and outside Git. Copy as
cURL can be parsed as inert text into a cookie jar; never execute the copied
command. The deployed importer and renewal steps are recorded in the IMG skill
memo and the PDF's final session-renewal appendix. No fixed session lifetime has
been established. Existing worker sessions load cookies once; after renewal,
resume with new worker sessions so the replacement jar is actually loaded.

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

`prepare_img_scaffold_cart.py` can prepare an explicitly scoped selection using
the saved mappings. `download_img_scaffold_cart.py` consumes a frozen cart
snapshot and explicit configuration. Cart capacity is 25,000 scaffold IDs;
the tested immediate FASTA export accepts ten per request. The verified
5,000-scaffold run used three concurrent exports, retained 11,895,880 nt, and
checked every ID/full length. Sequence checksums and original full records are
saved before authorized cart removal. Those download limits do not limit the
number of proteins in a mapping request. No CDS slicing or translation is used.

### Rolling cart downloads

Use `run_img_scaffold_downloads.py --config /absolute/job.json` to download an
explicit frozen list of mapped scaffolds through successive explicitly sized carts (currently 1,000 IDs per user instruction).
Start from [the external configuration](../config/img-scaffold-downloads.example.json).
Each JSON entry requires `taxon`, `scaffold`, `length`, and `selection` (the exact
`TAXON assembled SCAFFOLD` string); preserve source URLs and protein IDs as audit
fields. Taxon/scaffold pairs must be unique. All paths, credentials, runtime
settings and source-interface controls remain explicit external inputs.

Run with `--plan-only` first to verify compatible common-cache objects, prior
qualified full-scaffold exports and source project records. Only original whole
IMG/VR records with exact stored source identity, length and checksum qualify;
viral regions do not replace parent scaffolds. Imported records are saved to
the common sequence cache. The frozen queue and its SHA-256 are retained in
`missing_scaffolds.json` and `queue_plan.json`. Do not change the frozen inputs
or semantic configuration when resuming an existing job. Upload chunk size
may change on resume; the original request and every resume configuration are
retained. The total request deadline may also change on resume. Cart capacity
and the frozen download selection remain unchanged.

Launch the same command without `--plan-only` under `nohup`. The controller
holds a shared cart lock and submits one file of up to **1,000 IDs**
(`cart_upload_size=1000`) per empty cart. On resume it uploads only missing
IDs. It verifies exact cart IDs and
full lengths, then runs three ten-scaffold DNA export workers. Each batch gets
its own frozen snapshot, status, validated FASTA and receipts. Full sequences
are written to the common permanent cache before cart cleanup. Once the entire
batch passes validation, its entries are removed and removal is checked before
the next cart is loaded. Unexpected cart entries stop the controller without
mutation. Do not manually change the cart while the controller owns it.


Resume with the same command. Verified downloads can finish interrupted cleanup
without uploading the entries again. Network retries use configured delays and
reconcile uncertain uploads against live membership before repeating them.
The configured total request deadline also bounds progress-streaming cart
responses; these deadlines run on the main thread or in isolated export
processes. Isolated DNA exports have an additional configured process deadline; exhausted retries or
expired authentication checkpoint and stop. Root `status.json` names the active
child `transfer_status`; that child reports downloaded counts. Final
`full_scaffolds.fna` and `completion.json` cover cached plus newly downloaded
records after every requested common-cache object has been revalidated.

For the completed 73,420-protein mapping input, 73,190 proteins mapped to
72,081 distinct scaffolds (63,629,320 nt); 230 mapping misses are separately
reported. The November 10 restart baseline contained **2,257 verified requested full
scaffolds**, with **69,824** queued as thirteen 5,000-ID batches plus 4,824 IDs.
Live progress is recorded in the job status and source evidence, separately
counting DNA recoveries and explicit source gaps. The operating cart target is **1,000**, regardless of the
provider's advertised 25,000-ID capacity.

The earlier large cart was cleared after explicit user authorization. Deletion
requests use disjoint selections of at most 5,000 known IDs, with membership/count
reconciliation after uncertain responses. Count checks showed
13,100 → 8,100 → 3,100 → 0; zero was confirmed twice, followed by an actual
empty Scaffold Cart page check before loading new IDs. HTTP 200 by itself does
not prove removal. Preserve every completed DNA object while resetting a cart.

**Scaffold Cart is different from Scaffold Search History Cart.** The latter's
history-line count is not a scaffold count. Use
`main.cgi?section=ScaffoldCart&page=index` for actual scaffold membership.
`main.cgi?section=WorkspaceScafSet&page=home` provides a lightweight
"You have N Scaffold(s) in your cart" count without retrieving scaffold statistics,
depths or lineages. A header on an already-open streaming page can be stale.
The server's scaffold-statistics/depth/lineage progress messages describe cart
rendering, not nucleotide delivery.

IMG can return an HTTP-200 page whose JavaScript opens the official JGI OpenID
sign-in endpoint. This is classified as `browser_auth_required`, with no redirect
execution or session-parameter logging. Renew the saved browser session and
start fresh HTTP sessions. Large pages may stream progress indefinitely, so use
the configured total request deadline and bounded retries.

### Missing FASTA: report, skip and continue

The user explicitly requested recording `Fasta file not found.` responses and
continuing. Set `skip_missing_fasta: true` and an explicit persistent
`missing_fasta_report` path. The deployed list is
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/scaffolds/fasta_not_found.tsv`.
It is atomically updated and deduplicated by exact taxon/scaffold, with expected
length, reason, provider message, source URL and observation time.

Recognize only the configured literal messages in
`source_releases.json` → `scaffold_cart.missing_fasta_messages`, under an exact
requested FASTA identity. Preserve and fully validate valid records from the
same response. Unexpected identities, malformed data, authentication errors and
exhausted network failures retain their checkpoint/stop behavior. A diagnostic
request produced six explicit missing records and four valid full scaffolds;
one valid scaffold came from the same taxon as the missing records, so this
does not establish that the whole project is unavailable.

Each export and transfer saves validated DNA plus explicit unavailable-record
sidecars. The shared missing list and job-local report are durable before
checkpoint advancement or authorized cart cleanup. `downloaded_scaffolds`
counts valid DNA only; `unavailable_scaffolds` counts reported source gaps;
`processed_scaffolds` is their sum. Completion verifies that returned DNA and
reported gaps partition the frozen request exactly. No placeholder/error text
is written as nucleotide sequence. Final FASTA contains recovered records only.
Once all requested entries have a durable outcome, clear that cart and continue
with the next batch of at most 1,000. Resume verifies sequence/report checksums
and reuses positive and unavailable outcomes from that frozen job.

The common list records dated observations, not permanent biological absence.
A new job rechecks missing source records; the list is not automatically used
to suppress them forever. Evidence: `IMG_missing_fasta_skip_continue_20261111`.

### Direct export diagnostic and optional mapped-ID runner

A direct full-scaffold POST was verified using the configured normal export
control, `section=ScaffoldCart`, `export_type=fna-scaffold`, and exact repeated
`scaffold_oid=TAXON assembled SCAFFOLD` fields. Ten full records (12,027 nt) were
validated in the initial probe. A mapped-ID trial subsequently had 550 verified
contigs in its shared-cache-backed output (ten reused from the probe, 540 new).
That worker was stopped at the user's request to return to 5,000-ID carts; its
DNA remains cached. On November 11 the user explicitly switched back to this
direct route: ten scaffolds per HTTP request, three requests in parallel.

`run_img_mapped_downloads.py` runs the current direct route with
[external configuration](../config/img-mapped-downloads.example.json).
It bounds batches at the explicit configured maximum, fingerprints the official
mapping manifest, checks each selected ID/full length against that manifest,
and validates every returned FASTA. Explicit `export_request_fields` avoid
re-fetching the cart page for sequence export. It reads or changes no browser
cart and requires `clear_downloaded_entries: false`. Current production uses this direct route; cart controllers are stopped.
The 1,000-record local checkpoint size is distinct from the ten-record HTTP
request size. Cached DNA is reused, full lengths are checked, and explicit
missing-FASTA responses are reported and skipped.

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
The [PNG](../figures/IMG_mapped_scaffold_lengths.png) uses 60 equal-width bins in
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
