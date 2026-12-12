# Installation and reusable workflow

New users: start with the [Codex and repository quickstart](getting-started.md)
for installation, skill setup, and a small public-NCBI retrieval example.
For work inside NCBI, start with
[{{site.hosts.compute_short}} and the installed database paths](getting-started.md#case-1-inside-the-ncbi-perimeter--{{site.hosts.compute_short}}-and-existing-databases);
reuse those assets with your account's access. Outside NCBI, follow the
[SSH gateway connection instructions](getting-started.md#case-2-outside-the-ncbi-perimeter--connect-through-the-ncbi-gateway).

## Software and data are separate

Install this repository's requirements, DIAMOND with BLAST support and BLAST+.
The upstream cluster lookup software is
[drostlab/deepclust_dataretrieval](https://github.com/drostlab/deepclust_dataretrieval),
tested at commit `b406fec8460d8044697c057bcb8c34f63549d98e`.
DuckDB **1.5.6** is pinned because the upstream code uses an API removed in 2.0.
This repository does not vendor upstream software or the DeepClust data.

The [publisher's inventory](https://objectstore.hpccloud.mpcdf.mpg.de/deepclust/index.html)
provides checksummed archives. `scripts/deepclust/acquisition/download_deepclust.py DATA_DIRECTORY --dry-run`
plans them, and `--extract` performs validated streaming extraction. Its external
settings are in `config/downloader.json`; `--config FILE` overrides them. Record
sizes and available storage before a full acquisition.

Representative BLAST volumes, representative FASTA and the all-member database
are different assets. Split `.zst.000`, `.001`, etc. archives are pieces of a
single compressed stream: concatenate in order before decompression. They are
not independent BLAST volumes. The `.pal` alias lists the actual searchable
volumes; the SGE shard launcher reads that alias rather than guessing filenames.

## Protein IDs to nucleotide FASTA in one command

`scripts/deepclust/retrieval/retrieve_nucleotides.py` is the main entry point for a mixed list of protein
accessions. It calls the provider adapters, joins their results, and writes one
nucleotide FASTA plus an explicit protein-to-nucleotide relationship table. Run
it from a checkout with the Python requirements installed; helper modules remain
part of the repository. No DeepClust sequence Parquet, query FASTA, protein
sequence, search or cluster expansion is required for this input mode.

Copy `config/protein-id-retrieval.example.json` outside the repository and edit
your contact email, provider options, cache paths and parallelism. Then run:

```bash
python scripts/deepclust/retrieval/retrieve_nucleotides.py --input /path/to/proteins.txt \
  --output /path/to/results --cache /path/to/shared-cache \
  --config /path/to/retrieval.json
```

Use one ID per line; blank lines and lines starting with `#` are ignored.
Canonical DeepClust prefixes identify providers. Native MGYP, Ga-project and
standard NCBI protein accessions are also recognized. For ambiguous native IDs,
such as numeric IMG IDs, supply `--provider jgi` for that single-provider list.
Unrecognized identifiers are retained with an explicit reason. No namespace
guess based on sequence similarity is made.

The same command with `--plan` prints the provider commands and missing
configuration without creating files or accessing providers. A plan is not an
availability, capacity or file-count check. First-use catalogue and assembly
downloads can be large, and adapters can create per-record cache files. Review
the requested scope and storage before starting a bulk run.

| Configuration/provider | Route and requirements |
|---|---|
| `max_parallel_providers`, `progress_seconds` | Provider subprocess concurrency and progress interval. Within-provider rate limits/retries come from external runtime settings. |
| `defaults_file`, `sources_file` | Optional overrides for bundled runtime settings and pinned source releases. Input IDs, outputs and cache paths are explicit. |
| NR | Public NCBI `coded_by`, official single-accession IPG group and ELink routes, followed by complete nucleotide-record retrieval. NIH internal tools are not required. Suppressed/unlinked proteins can remain unresolved; the separate internal workflow remains available on the NIH network. |
| IMG/M | Set `providers.jgi.config` to an edited `config/img-retrieval-batch.example.json`. Supply its shared mapping/sequence/project caches, project catalogue, browser cookies and mapping/download settings. The driver overrides only the job input, output and protein-column fields. It uses current direct mapping/export, without scaffold-cart operation or automatic whole-project acquisition. |
| IMG/VR | Optional `providers.jgi.imgvr` object points to completed protein/nucleotide indexes. Exact unambiguous relationships are exported; legacy or taxon/contig-ambiguous candidates are excluded. Whole original viral contigs can feed IMG/M's shared cache before its pass. Viral regions remain labeled and do not count as full scaffolds. |
| MGnify | `prepare_metadata` prepares the pinned complete occurrence metadata, optionally from `metadata_parquet` (a local file). The adapter uses pipeline-specific full-contig routes and persistent assembly caches. Historical metadata recovery is still a separate procedure; this entry point does not silently merge historical candidate results. |
| AGNOSTOS | `prepare_metadata` resolves original source IDs from the pinned archive, optionally local `metadata`; `source_manifest` may supply verified source assets. The source adapter then retrieves available original records. Inaccessible historical assemblies remain unresolved; GOS original reads remain typed as reads. |
| MetaEuk | `published_catalogue` enables the verified original nucleotide-catalogue route. |
| MGV / GPD | Published nucleotide catalogues and their official protein/parent naming relationships. |
| Metaclust | Explicit INSDC identifiers plus optional `genbank_bridge` for UniParc/GenBank/IPG/BV-BRC. OM-RGC and JGI-specific asset acquisition are separate procedures unless a verified mapping/source FASTA is supplied. |
| TOPAZ / NovelFams | Supply source `mapping`/`fasta` or `gff`/`fasta` where available. This entry point does not invent missing source metadata or automatically download unresolved assemblies. |
| SRC / MERC | Reports the missing original nucleotide-parent relationship. A supplied verified mapping can recover records. LOGAN similarity searches are not automatically performed. |

Each provider can be disabled with `enabled: false`. Optional `mapping`, `fasta`
and `gff` paths configure generic adapters; the mapping TSV uses `protein_id`,
`contig_id`, and either `nucleotide_url`, `nucleotide_accession`, or a paired
full-contig FASTA. IDs in the mapping must match input IDs exactly. Specialized
IMG and published MetaEuk routes use their own configurations instead.
Keep source FASTAs immutable at their indexed paths; use a new path for a changed
source asset. Existing catalogue byte indexes are tied to the original file.

Example IMG/VR object (replace every path and choose the installed release):

```json
{
  "protein_index": "/path/to/completed/protein-index",
  "nucleotide_index": "/path/to/completed/nucleotide-index",
  "samtools": "/path/to/samtools",
  "release": "IMG_VR_2022-12-19_7",
  "memory_limit": "4GB",
  "threads": 2,
  "id_format": "deepclust"
}
```

Use `id_format: "native"` for native IMG IDs. IMG/VR index acquisition is a
separate setup operation; configuring these paths does not download a release.

`protein_to_nucleotide.tsv` preserves duplicate input rows and every returned
one-to-many link, along with provider, original nucleotide ID, FASTA ID, length,
SHA-256, record kind and mapping evidence. `nucleotides.fna` deduplicates by
provider, nucleotide ID and sequence checksum. It contains complete returned
records; no CDS trimming or translation is performed. A viral region or original
read can be a complete provider record without being a full genomic scaffold.
The externally configured `full_record_kinds` controls this classification.

`unresolved.tsv` includes missing IDs, failed occurrences and proteins recovered
only as shorter context types. `report.json` counts unique requested proteins,
proteins with any record, proteins with a full record, incomplete cases and
distinct nucleotide records. Success means at least one verified record, not a
guarantee of every occurrence across every source release. Provider-specific
selection rules are retained, including NR's ordered fallback and MGnify's
first successful compatible analysis per occurrence. An ID-only run cannot
validate against an amino-acid sequence supplied by the user. It checks identifier
relationships, nucleotide alphabet, lengths and byte checksums.

The common durable cache is `CACHE/protein_nucleotide.sqlite`, with compressed
DNA, mapping evidence and per-protein outcomes. Provider metadata, HTTP responses
and catalogues live under `CACHE/PROVIDER/`; IMG uses the shared caches specified
in its configuration. Recovered full records can be reused in a new output
directory without the earlier job's files. Distinct observed locations of the
same protein on the same nucleotide record are retained separately. When opened,
an older cache is backfilled into the occurrence-aware table. Cached MGnify
completion is scoped to the configured metadata release. The cache retains
verified historical relationships; changing release settings does not erase
previous evidence. Use a separate cache for a strictly isolated release
comparison. Shared cache files are stored at their actual paths; neither
symbolic links nor hard links are used. Request-specific logs, status and
queues belong in the output directory, outside provider caches.
When a new list mixes cached and new proteins, only missing/incomplete proteins
are submitted to providers. HTTP host pacing is shared across these subprocesses
through `CACHE/rate_limits/`, even when provider data caches are separate.

Repeat the identical command to resume. An existing output rejects changed IDs
or configuration. Failed providers do not suppress successful providers' exports;
inspect `report.json` and `work/PROVIDER/step-*.log`. Exit code 1 indicates a
provider process/validation failure. Exit code 0 can still mean
`finished_with_unresolved`; always inspect the report and unresolved table.
Independent jobs cannot write the same provider cache concurrently; an occupied
provider lock is reported as `provider_cache_in_use` and can be retried later.

## Scaffold accessions and lengths without sequence retrieval

Use the same ID-list entry point with `--mapping-only` when only parent
accessions and full nucleotide lengths are required:

```bash
python scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only \
  --input /path/to/proteins.txt --output /path/to/results \
  --cache /path/to/common-metadata-cache --config /path/to/providers.json
```

This mode exports `protein_to_nucleotide.tsv`, `unresolved.tsv`, `report.json`
and a live `status.json`. It does not export FASTA, retrieve nucleotide sequences,
translate CDSs, or launch assemblies/searches. Full lengths come from provider
metadata; CDS coordinates and protein lengths are never substituted. Protein
sequences may occur incidentally in provider metadata responses but are not used
for validation or retained in the mapping report.

| Adapter | Mapping and full-length source | Limits |
|---|---|---|
| IMG/M | Permanent mapping cache; optional local IMG protein metadata export; automatic exact Gene ID search and expanded-table metadata for unresolved records | The export covers public unrestricted metagenome, metatranscriptome and combined-assembly datasets only. Browser authentication remains necessary for unresolved remote lookups; taxon ambiguity remains unresolved. |
| AGNOSTOS, GTDB-derived IDs | Exact versioned nucleotide accession encoded in the protein ID, checked against NCBI nuccore ESummary | Other AGNOSTOS source namespaces need another metadata adapter; no newer accession version is substituted |
| NR | Public IPG/coded-by/ELink first; configured internal ID links second; public ESummary and internal full-record lengths | Internal mapping supports versioned WP accessions; public-only operation must be explicitly configured |
| MGnify | Two-table SQLite after publication; existing selected-occurrence cache and protein API fallback | Current SQLite integrity/publication pending. API-only parents may lack full lengths; historical recovery remains separate |

Other providers return `metadata_only_adapter_unavailable` in this mode; their
sequence-retrieval adapters are not silently run. For MGnify use the two-table
SQLite route once its publication receipt is complete, with `sqlite_index` and
`sqlite_cache_kib` configured explicitly. The current copy is on VAST and has
supported direct batch analyses, but full integrity/publication checks are pending.
See [database structure](mgnify-database-structure.md) for the exact state and SQL.

For IMG, configure `local_metadata_export` in the IMG batch configuration
referenced by the JGI provider. See [local IMG export](img-local-metadata.md)
for the exact fields, snapshot coverage, batching and sequence-retrieval limits.

The original occurrence Parquet and older protein/block index are not the
current local lookup route. `prepare_metadata` remains an optional selected-ID
builder when its source file actually exists; it does not authorize redownloading
the retired release. Reuse the existing selected-occurrence cache for older
retrieval tasks. A protein API 404 does not prove historical source absence.

Set `mapping_only.batch_size` and `mapping_only.cache_timeout_seconds` in the
external configuration. Provider concurrency uses `max_parallel_providers`.
Each completed batch persists in `CACHE/protein_metadata.sqlite`; verified IMG
relationships also remain in IMG's common mapping cache, and MGnify occurrences
remain in its release index. The metadata cache contains no DNA blobs. Its keys
include provider/source configuration fingerprints. It can be reused from other
job output directories with compatible configuration.

Every input row survives export, including duplicate inputs and all returned
parents. Separate taxon/assembly context prevents collisions between identical
short contig names. Parents with missing lengths are retained and reported.
Known positives survive partial failures. Conflicting lengths are flagged;
unresolved/incomplete lookups are retried on resume. No adapter guarantees a
global census of all historical occurrences. `complete` means the configured
metadata lookup finished for every input with a length.

HTTP calls retain the existing externally configured retry and pacing policy.
Authentication failures stop further live IMG batches until the next invocation;
successful providers remain exported. Resume the identical command after repair.
A changed input/configuration requires another output directory. Exit code 1
means the metadata report still has unresolved or incomplete lookups. The design
uses consolidated SQLite/log/report files, not a file per protein or request.

## Authorized SRC/MERC searches against LOGAN

`scripts/deepclust/providers/logan/search_logan_proteins.py` runs the same-run LOGAN approach in batches. It requires
both protein IDs and AA sequences in a TSV and produces alignment candidates.
Copy `config/logan-protein-batch.example.json` and supply a fresh LOGAN presence
table, shared BLAST-cache path, common candidate SQLite path and output:

```bash
python scripts/deepclust/providers/logan/search_logan_proteins.py plan --config /path/to/logan-batch.json
python scripts/deepclust/providers/logan/search_logan_proteins.py run --config /path/to/logan-batch.json
```

The configuration requires an explicit selection mode. For this project use
`search_union`: a protein must have its own E-value strictly < 0.01 in either
the member-refined representative results or the fresh full search. A qualifying
hit in one source is sufficient; do not require both. Raw
cluster-expanded `proteins.tsv` supplies AA sequences only; membership or a
representative's score does not qualify a member. The driver records source
checksums, emits `selection_audit.tsv` with the measured qualifying E-values,
and writes the actual `selected_proteins.tsv`. An omitted selection configuration
fails before downloads. `explicit_input` is available only as an explicit choice
for an independently supplied protein list.

Each process handles all queries from one source run. Existing databases are
validated and reused. New downloaded assemblies are streamed from zstd into
`makeblastdb`, validated, and retained as BLAST databases; owned compressed input
is then deleted. No decompressed whole-assembly FASTA is retained. Successful
logs can be removed with `delete_success_logs`. Database receipts and candidate
evidence remain. Fixed worker scratch paths avoid per-protein output folders.

The script uppercases AA and preserves all stop symbols. E-value, SEG, target
limit, worker count and threads are explicit configuration. No coverage filter is
added. Matching full contigs are extracted with `blastdbcmd` and checked for
identifier, length, alphabet and SHA-256. Similarity does not establish an original
catalogue parent, even when a candidate alignment is exact.

Common SQLite storage retains candidate links and run/protein outcomes. After all
attempts, the driver exports `proteins.tsv`, `hits.tsv`, `unresolved.tsv`,
`matching_full_contigs.fna` and `summary.json`. Unitig-only runs remain unavailable
for this contig workflow. Failed runs get configured delayed retries while other
runs continue. Repeat the identical command to resume; input/configuration/code
fingerprints must match. It can run under `nohup`; inspect `status.json` for progress.

The November 12 SRC batch has explicit user approval for the per-run database file
count and deletion of downloaded LOGAN inputs after validation. This does not
authorize unspecified bulk file creation for future projects.

## Search and cluster expansion

For a shell-only example, see [search representatives on the farm](search-representatives.md).
Codex is optional; the scripts submit and merge jobs directly.

1. Validate the representative database and query FASTA.
2. Copy `config/shard-search.example.json` to an external job config and fill in
   query, database, output paths, executables and scheduler settings.
3. Run `python scripts/deepclust/search/search_diamond_shards.py submit --config /path/to/job.json`.
   Each BLAST volume receives the same protein query. A held merge job validates
   every shard's status, checksum and row count; a finished SGE task alone is not
   accepted as success. Full-database letter counts preserve a common E-value
   search space. Manifests retain commands and timings.
4. Expand hit clusters with `LOGAN.expand_diamond_hit_clusters.py`. The source
   protein Parquet columns are `f0` accession, `f1` amino-acid sequence, `f2`
   cluster ID, `f3` global row number. Supply the sequence and cluster-index paths
   explicitly. See the retrieval skill for upstream flags and cross-row-group
   validation. The annotation table alone cannot provide member sequences.
5. Prepare source jobs:

```bash
python scripts/deepclust/retrieval/prepare_nucleotide_jobs.py \
  --input /path/to/expanded_hits.tsv --root /path/to/nucleotide_jobs
```

The output retains all BLAST columns and adds `cluster_id`, `member_id`, and
`member_sequence`. A direct subject is an accession originally in `sseqid`;
cluster-expanded proteins are additional members. Counts per project must state
which of these sets is being counted.

## Retrieve complete source contigs

For a prepared multi-provider run, `launch_nucleotide_jobs.py` dispatches IMG
through `retrieve_img_batch.py` and NR through `nr_internal_id.py`, including
its internal/public mapping and full-record retrieval fallbacks. Supply an
[IMG batch configuration](../config/img-retrieval-batch.example.json) and an
[NR route configuration](../config/nr-internal-route.example.json) when those
providers are present. The IMG input must be this run's `jgi/hits.tsv`; the NR
accession file must cover exactly the unique proteins in `nr/proteins.tsv`, one
versioned accession per line (with or without the `NR_` prefix). NR results are
published back into the supplied run using `--update-run`. Connection credentials
remain in the existing private connection/configuration files, never in the
route JSON. Server/database/user and runtime values can use the existing external
source/default settings or the supported NR route overrides.

```bash
python scripts/deepclust/retrieval/launch_nucleotide_jobs.py \
  --root /path/to/nucleotide_jobs \
  --img-config /path/to/img-job.json \
  --nr-config /path/to/nr-route.json \
  --mgnify-cache /path/to/MGnify_cache \
  --dry-run
```

Remove `--dry-run` to launch the configured workers. Missing route settings or
mismatched inputs stop planning before any worker starts; no automatic fallback
to the old public-only NR or project-index-only IMG wrapper is made. IMG locks
are checked at the configured output directory as well as the prepared source
directory. Its consolidated export is at the configured IMG output, while the
other source workers retain their documented per-provider output contracts.

Use the source-specific memo and matching release. NR supports internal mapping
with public fallbacks. IMG uses the configured local JGI protein export for exact native-ID mappings. The **Expanded Gene List → JSON table** is the online fallback for unresolved known-taxon records. Use
`map_img_requested_proteins.py` with the
[external configuration example](../config/img-batch-mapping.example.json):
50 proteins per batch and three concurrent batches were verified. Unmappable
proteins are skipped into an explicit TSV; authentication/transport/schema
failures retain checkpoints. See the [complete IMG procedure](img-scaffold-retrieval.md).
Mapping produces parent IDs and full lengths; complete nucleotide retrieval
then reuses the shared sequence cache or fetches only missing full scaffolds. The downstream search is
TBLASTN against full contigs.
MGnify needs complete occurrence metadata,
exact assembly/analysis versions and the source contig name. See `providers.md`.

`export_nucleotide_hit_rows.py` attaches task-state records to each original hit
row. It preserves failures as rows with reasons and expands one-to-many records.
Use `--sequence-mode inline` to include the full nucleotide sequence or `path`
to retain paths without repeating large sequences in TSV. Separate full FASTA
and provenance are also retained by the source workers.

## Catalogue and census reuse

Protein-guided raw-read assembly is documented separately below; it is an
explicit candidate reconstruction route, not an identifier-mapping fallback.

- `download_img_genome_list.py` exports public IMG search/browser partitions.
  `merge_img_catalogues.py` validates and merges them by taxon ID.
- `build_img_metadata_search.py` combines the full GOLD SQLite database and
  current public IMG catalogue, adding full-text search. `search_img_metadata.py`
  accepts `--db`, `--query`, `--kind` and `--limit`.
- `catalogue_deepclust_img.py` enumerates IMG project labels across the full
  accession table. `compare_img_project_lists.py` compares exact GOLD Ga IDs.
- `count_deepclust_sources.py` provides a resumable full-source census. Its
  worker count, chunk size, checkpoint interval and paths are explicit options.
  Reuse a completed scan; do not rescan billions of rows for routine status.

Run long jobs detached with file logging and saved launch manifests. The actual
working environment uses separate source caches; paths in historical memos are
records of that deployment, not executable defaults for a new installation.

## Protein-guided assembly from raw SRA reads

`scripts/deepclust/search/assemble_sra_protein.py` accepts protein FASTA targets and one SRR/ERR/DRR run.
It uses NCBI **saute_prot**, which assembles nucleotide paths from Illumina reads
guided by protein sequences. `saute` itself takes nucleotide targets.
See the [official documentation](https://github.com/ncbi/SKESA#saute---sequence-assembly-using-target-enrichment)
and [SAUTE paper](https://doi.org/10.1186/s12859-021-04174-9).

Installed official release: [skesa.2.4.0_saute.1.3.0_2](https://github.com/ncbi/SKESA/releases/tag/skesa.2.4.0_saute.1.3.0_2).
On the current host the binaries are under
`${SAUTE_ROOT}/`.
That directory contains `saute`, `saute_prot`, pinned README/license and
`installation.json` with download URLs, sizes and SHA-256 checksums.
Both binaries report version 1.3.0; the protein binary includes `--sra_run`.
The official binary worked on this host without compiling or installing dependencies.

Copy [the external configuration](../config/saute-protein.example.json), set its
executable path and resource/assembly settings, then plan:

```bash
python scripts/deepclust/search/assemble_sra_protein.py --protein-fasta /path/to/targets.faa \
  --sra-accession "$SRA_RUN" --genetic-code "$GENETIC_CODE" \
  --config /path/to/saute.json --output /path/to/new-output --plan
```

Remove `--plan` to run. Planning reads inputs and the binary's help/version;
it does not access SRA or create output files. `--genetic-code` is required:
the protein assembler translates graph segments internally, so the caller must
choose the appropriate code. No separate translated-CDS validation is performed.
`cores`, `estimated_kmers`, `max_variants`, `extend_ends` and `additional_args`
are external settings. The template enables `extend_ends` to request unambiguous
extension beyond the protein-guided graph; it does not guarantee recovery of a
whole chromosome, original contig, or every possible variant. `estimated_kmers`
is a sizing hint in millions, **not a RAM limit**. Remaining biological settings
use the pinned executable's documented defaults; overrides belong in
`additional_args`. Output/input/identity flags cannot be overridden there.

The default read route is native NGS/SRA access (`--sra_run`). It records the run
accession but does not independently fingerprint the streamed reads or manage
an SRA Toolkit cache. Live SRA access was validated for ERR1700690; the requested protein produced
no assembly under the recorded settings (see the consolidated report). Existing local raw reads can instead be supplied with
`--reads /path/to/mate1.fastq.gz,/path/to/mate2.fastq.gz` (or one file; use
`--interleaved` for interleaved mates). Local reads are SHA-256 fingerprinted;
their association with the supplied run is the caller's assertion. The wrapper
does not download extra FASTQs, delete supplied reads, or touch LOGAN caches.

Each run creates a new directory with seven files: the unchanged `targets.faa`,
`request.json`, `saute.log`, `summary.json`, `assembly.gfa`, `all_variants.fna`
and `selected_variants.fna`. Existing output directories are refused. The full
sequences emitted by SAUTE are retained without trimming to the target. The
all-variants output is capped per graph by `max_variants`; selected variants
represent graph elements and are not a list of all possible paths. The graph
is preserved. Outputs are **new assembly candidates**, not official accession
relationships; they are not inserted into the authoritative mapping cache.
Run receipts record input/configuration/software fingerprints, command, timing,
output checksums, nucleotide FASTA integrity and failure/no-assembly outcomes.
They do not claim that a similarity target proves original-parent identity.

Validation used a synthetic protein and tiled raw reads, reconstructing its
known nucleotide sequence with additional flanking sequence. CI uses mock
binaries for failure and provenance tests; to repeat the real synthetic test:

```bash
SAUTE_PROT_BINARY=/path/to/saute_prot python -m unittest discover \
  -s tests -p test_saute_protein.py -v
```

## NR mapping capabilities

For the combined NR route, set `providers.nr.mapping_mode` to `public_then_internal`
and `internal_config` to a copy of `config/nr-internal-route.example.json` with
explicit internal access settings, including the path to the local `site_config`.
Public IPG is queried first; internal ID mapping
runs afterward even when public links exist. The resolver retains the union and
retrieves each exact full nucleotide record once. A failed mapping source is
reported as an incomplete census, with successful records preserved.

Without internal access, explicitly select `mapping_mode: public_only`. This
mode uses official public mappings and must not be described as a combined census.
The old sample configuration's implicit public-only NR choice is no longer used.
Root commands remain stable; moved helper paths are indexed in [code layout](code-layout.md).


### MGnify scaffold mapping and routing index

The normalized index contains two tables: unique numeric protein-to-scaffold
links and one selected scaffold description with length, assembly and pipeline.
Batch lookup joins them without rereading the original metadata. See the
[database structure](mgnify-database-structure.md) for fields, sequence locations,
conflict handling, batch routing, and build/restart guarantees.
