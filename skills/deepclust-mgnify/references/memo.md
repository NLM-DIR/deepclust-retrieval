# MGnify: current retrieval procedure

Use one explicitly configured shared MGnify cache for metadata, objects and
indexes. Search outputs and pilot builds belong outside that cache. Do not create
symbolic links or hard links in caches.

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

## Current route and boundaries

Use the two-table VAST SQLite index for batch protein-to-scaffold mapping.
Its copy is complete; integrity validation and the standard publication receipt
remain pending. Read-only HMM analyses have succeeded. The original occurrence
Parquet is retired, and old protein/block lookup instructions are superseded.
Do not restart those builds, redownload metadata or repeat timing queries for
routine lookup. Source schema, SQL, storage policy and validation boundaries are
maintained in [database structure](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/mgnify-database-structure.md).

Use explicit input/cache/output paths and external runtime/release configuration.
Batch thousands of IDs, preserve every distinct parent, save results for reuse,
and distinguish metadata mapping from completed nucleotide retrieval. The
standard `SQLiteIndex` reader requires its completed receipt; successful manual
read-only queries do not remove that gate. The loader still includes automatic
checksum/benchmark stages that were waived or stopped for the current migration.
Do not rerun it merely to manufacture completion.

## Release provenance and missing links

DeepClust Supplementary Table 4 identifies its MGnify source as 2022_05.
The current lookup cache uses 2026_07; MGnify documentation checked in November
2026 identifies that same release for the portal and FTP. Recheck release
provenance before calling the local cache outdated. The source table's MGnify
count differs from the 2022 README total, and its release label is later than
the paper's broad March–April collection window; neither discrepancy provides
an exact download day or a per-accession removal reason.

Distinguish no link-table row, absence from the sequence catalogue, absence of
a representative API record, and failure to download a known contig. The 2022
README documents sequences without source metadata. Historical recovery has
confirmed that case for specific earlier query IDs, but do not assign that cause
to all new HMM misses. API 404 can occur for IDs with current local links.
All-model missing-link totals must deduplicate MGYP accessions across models;
per-model totals overlap. Exact-ID sequence membership checks are a separate
operation from indexed protein-to-contig link checks. Preserve source-controlled
results and details in the canonical MGnify report and consolidated evidence.

## Source lookup and complete records

1. Reuse the global protein/scaffold index and compatible sequence caches. The
   selected-occurrence SQLite retains coordinates/strand absent from the global
   two-table index; use it when auditing that older retrieval set.
2. Resolve assembly ERZ to analysis MGYA, following pagination and choosing the
   occurrence-compatible pipeline. Pipeline version comes from metadata, not ID
   shape or collection date; normalize floating-point 4.1 values.
3. For pipeline 5.0 request the exact full contig. For 4.1 stream the published
   gzip assembly to BGZF and reuse its indexed compressed copy; do not retain
   an uncompressed assembly or a duplicate transport gzip. Validate
   full identifiers, known lengths and available coordinate bounds.
4. If the MGnify route fails, an explicit original versioned ENA accession may
   supply the same record. Do not choose a similar protein or a newer assembly.
5. Preserve successful links and per-occurrence errors. Refresh aggregate exports
   after a standalone repair; a stopped main worker will not refresh them.

```text
https://www.ebi.ac.uk/metagenomics/proteins/api/v1/protein/{MGYP}
https://www.ebi.ac.uk/metagenomics/api/v1/assemblies/{ERZ}/analyses?format=json
https://www.ebi.ac.uk/metagenomics/api/v1/analyses/{MGYA}/contigs/{URL_ENCODED_CONTIG_NAME}
```

Check connectivity and response content before interpreting errors. Detailed
protein API records cover MGnify representatives, which are not the same selection
as DeepClust representatives. A 404 is not proof of missing historical sequence or
DNA. The older DeepClust snapshot and the pinned current occurrence release must
be treated as separate inventories. For misses, follow the
[historical investigation](metadata-misses.md); do not apply previous miss counts
to a newly selected HMM hit set.

The ID-only entry point is `scripts/deepclust/retrieval/retrieve_nucleotides.py`; its MGnify adapter supports
`--accessions-only`. Supplying no AA does not cause a sequence-mismatch failure.
The global mapping planner, selected-occurrence retrieval and historical recovery
are separate implementation paths; none proves all-release completeness.
No translation is performed unless explicitly requested.

## Historical recovery

Use `index_mgnify_legacy_headers.py` only with complete archive and exact-ID scan
receipts whose source, requested IDs, byte counts and matched rows agree. A
selected-ID header index is not a global metadata index. The 2019 assembly table
uses commas between ERZs; keep delimiters external and preserve multiple parents.

`index_mgnify_cached_assemblies.py` inventories existing assembly/index receipts.
`recover_mgnify_legacy_cached.py` requires explicit configuration, protein list,
header index, assembly manifest and output. It accepts exact identifiers or a
unique configured delimiter-qualified extension, rejects ambiguous aliases and
invalid coordinates, and exports full contigs with diagnostics. Never match by
ordinal or assume that the same ERZ guarantees the same contig namespace.

For the cleaned shared-search set, `analyze_shared_retrieval_gaps.py` distinguishes
validated cached parents, incompatible identifiers, uncached assemblies and
missing historical headers. Isolated recovery candidates are not merged
production recoveries. Translation remains opt-in. Use project locks for shared
metadata updates; do not remove locks to work around concurrent startup.

## Repairs, evidence and maintenance

Use [targeted error recovery](error-recovery.md) for typed transport failures,
truncated bodies, partial occurrences and exact-version ENA fallback. Do not
reset all unresolved tasks to retry a few errors. Cache metadata misses and
source request errors separately.

Counts and input-specific evidence belong in `data/project-evidence.json` and
the canonical report. The older acquisition, cleaned shared-search subset and
new model-specific representative analyses are different populations. The
[SRC–MGnify report](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/src-mgnify-sra-comparison.md)
covers full pinned run inventories, not a protein-hit subset.

Follow the shared batch/storage contract. Never put databases in `/tmp`, change
an unspecified user choice, or create thousands of files without explicit approval.
Keep installed and repository skills synchronized. When tests change, update their
validation document and PDF; do not present historical fixtures as new live tests.

## Model-specific scaffold-length reports

For multiple requested models, prepare all MGnify ID lists in one pass over the
validated merged HMM table with `prepare_model_mgnify_requests.py`. Use explicit
analysis configs and output paths. It verifies the full hit checksum/count,
retains each protein once per model and records the selected-file checksum.
`plot_phage_integrase_scaffold_lengths.py` accepts that `selection_receipt`,
checks the input fingerprint, loads the complete requested set into memory and
uses the read-only VAST SQLite database. With `lookup_strategy: two_stage`,
read indexed protein-to-contig links first, aggregate contig multiplicities,
then load distinct contig IDs into an in-memory primary-key table and fetch
lengths in that order. This avoids repeated scattered scaffold lookups while
preserving one count per selected protein–contig link. Compact in-memory link
arrays preserve per-protein outcomes if any contig length is invalid or absent.
Do not reread the full HMM table separately for each model or repeat completed
SQLite lookups to redraw plots. Reuse saved length frequencies and the existing
`fit_mgnify_scaffold_length_tail.py` for the requested declining-tail regression.
Count a scaffold once per linked selected protein. Label full-member reports
separately from representative reports and retain their distinct populations.


For all-model length plots, use `plot_mgnify_all_model_lengths.py` with an explicit
configuration. Reuse completed model distributions; select remaining MGYP/model
memberships in one source pass. Query links in a single memory-resident batch,
then distinct contig IDs in primary-key order. A contig contributes once per
selected protein linked to it in each matched model; neither model overlap nor
shared scaffolds should be collapsed out of the histogram. Reconcile per-model
linked/missing counts with the independent all-model link audit. Save length
frequencies so redraws do not repeat SQLite queries. The single combined length PNG lives
in `figures/mgnify/`; other overview plots remain separate. Small samples
may not support the declining-tail regression; report insufficient populated
bins or constant counts explicitly and still publish their length histogram.

## Combined model-length figure

Publish all model-length distributions in one PNG using the existing
`fit_mgnify_scaffold_length_tail.py` renderer's external `combined_figure`
configuration. The all-model batch forwards this configuration and reports the
single output. Saved histogram receipts permit replotting without rereading the
HMM table or querying SQLite. Keep representative-only comparisons explicitly
labelled and separate from full-member counts. The former individual PNGs were
removed after all their distributions were retained in the combined image; keep
model descriptions in the figure-directory README.

## Indexed 2022 assembly lists

For the entire downloaded 2022_05 assembly table, use
`mgnify_assembly_index.py` and the common VAST cache's
`historical/2022_05/assembly_index/`. It preserves exact MGYP IDs and original
ERZ lists. `probe_mgnify_legacy.py` prefers the completed table, and the main
metadata mapper accepts `legacy_assembly_index` as an assembly-only fallback.
Never interpret these records as mapped contigs or infer a contig length.
Do not redownload an archive retired after full table/source validation; reuse
the table. The download URL, checksum, schema, deletion gate and batch commands
are in [the database structure document](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/mgnify-database-structure.md#historical-protein-to-assembly-table).


## Missing SQLite completion receipt: targeted recovery

A `FileNotFoundError` from `SQLiteIndex` can mean the required `complete.json`
is absent while `mgnify.sqlite` is present. Check the exact missing path before
claiming a missing database or protein. The existing publication-validation
requirement remains in force; do not fabricate a receipt or mark integrity
validation complete. A separately labelled read-only diagnostic lookup can be
cross-checked against the live exact-protein API, assembly analysis inventory
and exact full-contig endpoint. Cache the verified live relationship and full
sequence, with diagnostic provenance, then refresh the batch export. This does
not validate the entire SQLite database.

Verified example: MGYP003328993609 maps to ERZ2439941, pipeline 5.0 analysis
MGYA00585774, contig ERZ2439941.57633-NODE-57638-length-972-cov-3.035754.
The local diagnostic took 0.04 seconds; the live protein and contig endpoints
both returned HTTP 200, and the complete sequence contained 972 nt. The mapping
and nucleotide record are now in the common metadata/sequence caches. No
nucleotide translation was performed.

## Cache naming: check before creating directories

Cache paths must be shared by provider and data type, never named after a search
day, query, model or batch. Put request-specific artifacts in the configured
search output, not the persistent cache. Follow the [cache directory naming
rule](../../deepclust-retrieval/references/batch-protocol.md#cache-directory-names) before creating or moving a directory.
# MGnify90 representatives for DIAMOND

The MGnify 2026_07 MGnify90 representative sequences are published as
`mgy_clusters.fa.gz`; they are distinct from DeepClust representatives and from
the MGnify protein-to-contig SQLite index. The checked release lists
1,661,142,385 representatives. Use the published release URL and checksum,
explicit paths and thread count with
`scripts/deepclust/providers/mgnify/build_representative_diamond.py`.
The script verifies the compressed FASTA, builds directly from it, and checks
the resulting DIAMOND sequence count. A download or failed build is not a
completed database; consult its explicit status and output before claiming it.
With explicit `--remove-fasta-after-validation`, remove the compressed
representative FASTA after the DIAMOND database passes the count check.

For current MGnify90 representative searches, use the separate membership and
protein-sequence Parquet files to expand only representative hits with E-value
strictly below 10, then rescore all selected members against their originating
queries. Use `run_representative_search.py` and `search_selected_clusters.py`
with explicit paths and the same search settings and full MGnify search-space
size. The full sequence Parquet is not a DIAMOND database. For source URLs,
release sizes, checksums, output fields and the procedure, see
`docs/mgnify-database-structure.md`.
