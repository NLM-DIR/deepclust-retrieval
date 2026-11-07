# Full nucleotide contig retrieval

All job paths are now required CLI parameters. Generic defaults and pinned source releases are external JSON files beside the scripts; see README.md and configuration_audit.json. No script silently chooses the historical example run.

Input is the expanded DIAMOND cluster TSV. All original BLAST columns, cluster IDs,
member IDs and member protein sequences remain in each source's `hits.tsv`.
`proteins.tsv` contains unique proteins, prioritizing the original BLAST subjects
by bit score before the remaining cluster members.

Prepare once, then launch independent, resumable jobs:

```bash
python3 scripts/deepclust/prepare_nucleotide_jobs.py --input /path/to/expanded_hits.tsv --root /path/to/nucleotide_by_db
python3 scripts/deepclust/launch_nucleotide_jobs.py --root /path/to/nucleotide_by_db --project-cache /path/to/IMG_cache --mgnify-cache /path/to/MGnify_cache
```

Each source has its own executable Python entry point:

| Source | Script | Retrieval method |
|---|---|---|
| JGI IMG | `retrieve_jgi_contigs.py` | Project metadata catalogue; exact gene-to-scaffold GFF or mapping plus full FNA |
| MGnify | `retrieve_mgnify_contigs.py` | Exact MGYP sequence verification, assembly analyses, v5 full contig endpoint; older processed assemblies cached and indexed once |
| AGNOSTOS | `agnostos_metadata.py`, `agnostos_source_contigs.py` | Published gene/contig/sample mappings, original Tara assemblies, genome FASTAs and GOS source reads |
| MGV | `retrieve_mgv_contigs.py` | Publisher's complete MGV genome FASTA, indexed once locally |
| Metaclust | `retrieve_metaclust_contigs.py` | Embedded nucleotide accessions; mapping for local contig names |
| GPD | `retrieve_gpd_contigs.py` | Publisher's complete GPD nucleotide FASTA, indexed once locally |
| SRC | `retrieve_src_contigs.py` | Records SRA runs; requires independently verified nucleotide mapping |
| NCBI NR | `retrieve_nr_contigs.py` | Protein sequence verification and `coded_by` accessions, then full nuccore records |
| MetaEuk | `retrieve_metaeuk_contigs.py` | Encoded source contig ID and local source assembly, or explicit mapping |
| MERC | `retrieve_merc_contigs.py` | Records SRA runs; requires independently verified nucleotide mapping |
| TOPAZ | `retrieve_topaz_contigs.py` | Encoded source contig ID and local source assembly, or explicit mapping |
| NOVH3AHU IDs | `retrieve_novh3ahu_contigs.py` | Explicit mapping to the embedded UHGG/GMGB source genome |
| NOV2M07A IDs | `retrieve_nov2m07a_contigs.py` | Explicit mapping to the embedded GEM source genome |

These scripts share persistence, download validation, and FASTA handling in
`nucleotide_common.py`. They never replace full contigs with CDS or back-translated
proteins. SRC and MERC originated from protein-level Plass assembly, so their
catalogue identifiers alone cannot identify an original nucleotide contig.
GPD and MGV downloads are complete catalogue nucleotide records; GPD prophage
records are not automatically claimed to be the larger original bacterial scaffold.

## Local JGI metadata catalogue

Persistent cache root: `/netmnt/vast01/gp/home/tolstoy/IMG_cache/`.
Public GOLD bulk exports and the indexed project catalogue live in `catalogue/`.
`download_img_catalogue.py` downloads these exports once and reuses them on later
runs. `img_project_cache.py` maintains project aliases, versioned files, source
checksums, immutable content objects, download locks and byte-range resume.
The same project files can serve any subsequent protein search.

Use `img_project_cache.py register`, `fetch`, and `index` to register a project,
cache available full FNA/GFF files with their JGI file IDs, and build the
gene-to-contig and full-FASTA byte indexes. All commands support `--help`.
The JGI retrieval worker automatically consults these shared indexes before
reporting an unresolved protein.

`audit_img_restoration.py` groups the projects represented in the expanded hits,
caches their exact JGI file inventories, and reports the projects needing
restoration. It performs GET queries only and never submits a restoration request.

```bash
python3 scripts/deepclust/jgi_download_metadata.py
```

This performs public GET queries to `https://files.jgi.doe.gov/search/`, grouped by
source project, and stores file inventories, IMG taxon IDs, and availability states
in the shared cache's `catalogue/project_files.sqlite`. `jgi/project_to_img.tsv`
exports the project lookup. This is separate from the complete public GOLD
project catalogue in `catalogue/metadata.sqlite`.
Metadata does not provide the gene-to-scaffold relation: retrieve the relevant
annotation bundle/GFF, `names_map` and nucleotide FNA for each project. Files on
tape require restoration through JGI, and data download may require JGI login.
This metadata script neither requests restoration nor changes project state.

## Supplying verified source mappings

Every script accepts `--mapping mapping.tsv`. Columns are `protein_id`, `contig_id`
and either `nucleotide_url` or `nucleotide_accession`. The URL must identify a FASTA
containing the exact contig ID. For local assemblies, provide `protein_id` and
`contig_id` with `--fasta assembly.fna`. JGI also supports `--gff genes.gff --fasta
assembly.fna` when GFF3 CDS identifiers exactly match the original source gene IDs.
Run with `--retry-unresolved` after adding the missing mapping.

## Outputs and completion

The default output root is the DIAMOND run's `nucleotide_by_db/` directory. Each
source produces `state.sqlite`, `status.json`, `protein_to_contig.tsv`,
`unresolved.tsv`, `full_contigs.fna`, and per-contig FASTA files with checksums.
Shared HTTP cache and per-host rate limits avoid duplicate downloads and excessive
request rates. Each source's durable SQLite state permits interruption and restart.
A full-contig FASTA is deduplicated within its source, while mapping rows preserve
all protein-to-contig links. Unresolved proteins are explicit and are never counted
as downloaded. A finished process with unresolved IDs reports
`finished_with_unresolved`, not `complete`.

MGnify's current small-record API covers representatives only. Use
`mgnify_bulk_mapping.py` to download the complete release metadata and index exact
MGYP occurrences for every requested protein, including nonrepresentatives.
Pipeline versions older than 5.0 use the processed assembly FASTA instead of the
direct contig API call.

```bash
nohup /netmnt/vast01/cbb01/tolstoy/software/deepclust_dataretrieval/.venv/bin/python -u \
  scripts/deepclust/mgnify_bulk_mapping.py \
  --cache /netmnt/vast01/cbb01/tolstoy/MGnify_cache \
  --root /path/to/run/nucleotide_by_db --workers 4 --retrieve \
  > /netmnt/vast01/cbb01/tolstoy/MGnify_cache/bulk_worker.log 2>&1 < /dev/null &
```

The cache directory must exist before the shell redirects its log there. The
production launcher uses absolute script paths. If a representative-only worker
already runs, supply its verified `--handoff-pid`: after mapping, the bulk job
checks the PID's start time, stops that worker, waits for its process lock, and
retries unresolved proteins using the completed occurrence index. Completed
contigs remain in the run database. Without a handoff PID it waits for any existing
worker to finish; do not start duplicate workers against the same run.

The downloader journals SHA-256 digests for fsynced 256 MiB ranges in
`metadata_download.sqlite`, checks HTTP byte ranges and source ETag/Last-Modified,
and resumes committed ranges. The `.partial` file is sparse: its apparent size is
the expected full file size, not downloaded bytes. Read `bulk_status.json` for real
received/committed byte counts, speed, ETA and pipeline stage. It reports at least
once each minute while downloading or scanning metadata. The final Parquet is
published only after all ranges and the required schema are present.

After download, a bounded-memory row-group scan first reads only protein IDs and
loads occurrence columns only for groups containing requested IDs. Row-group
checkpoints and `occurrences.2026_07.sqlite` permit restart. Completed searches
record absent IDs explicitly; partially scanned IDs are never declared absent.
Mapping exports in the source run directory are `bulk_occurrences.tsv` (all
locations), `hits_with_bulk_occurrences.tsv` (every original hit column and full
protein sequence preserved, repeated for each occurrence), and
`bulk_mapping.complete.json` (found/not-found totals, also printed on screen).
The contig worker reads the occurrence index directly, bypassing the representative
protein endpoint. Evidence distinguishes accession-based release mappings from
API mappings with verified amino-acid sequences. Bulk contigs must have the exact
FASTA header and length given by the release; they are not coordinate slices.

References:
- https://docs.mgnify.org/src/docs/mgnify-proteins-contig-sequences.html
- https://files.jgi.doe.gov/apidoc/
- https://img.jgi.doe.gov/docs/submission/index.html
- https://github.com/soedinglab/plass
- https://portal.nersc.gov/MGV/MGV_v1.0_2021_07_08/
- https://ftp.ebi.ac.uk/pub/databases/metagenomics/genome_sets/gut_phage_database/


MGnify investigation (2026-11-05):

- Current representative lookup: `https://www.ebi.ac.uk/metagenomics/proteins/api/v1/protein/MGYP...`.
  Require an exact amino-acid match before accepting its occurrence metadata.
- Occurrences supply assembly accession (ERZ), MGYC, exact contig name and gene
  coordinates. Resolve ERZ through the assembly analyses resource to MGYA.
- Pipeline 5.0 supports `/api/v1/analyses/MGYA.../contigs/{encoded-contig-name}`.
  For older pipelines, follow analysis downloads and select exactly the FASTA
  labelled `Processed contigs`. Follow its `links.self`, cache the gzip, decompress
  once and build a byte-offset index. Match complete FASTA IDs exactly.
- Older processed assemblies use `/netmnt/vast01/cbb01/tolstoy/MGnify_cache/cache/`;
  downloaded per-hit contigs remain in the run's `nucleotide_by_db/mgnify/contigs/`.
- A current protein-API 404 does not establish absence from MGnify. Nonrepresentatives
  require release occurrence metadata. The 2026_07 metadata Parquet is
  546,647,111,537 bytes, with 8,548,176,522 rows and 69,564 row groups. The saved
  footer-only artifact in `MGnify_cache` is metadata for planning, not a readable
  copy of sequence or occurrence rows. Both tested MGYP IDs intersect every row
  group's protein-ID statistics: scanning just that column is 50,876,454,653 bytes.
  The bulk helper downloads the full file once for local reuse. Inspect live
  receipts to determine whether acquisition and mapping have completed; the
  footer-only artifact from the earlier investigation is not the full metadata.
- Verified example: `MGYP003384272422` has an exact protein-sequence match and maps
  to `ERZ1761052.200-contig-1240`, analysis `MGYA00585507`; the downloaded complete
  nucleotide contig is 185,531 bp.
- Official instructions: https://docs.mgnify.org/src/docs/mgnify-proteins-contig-sequences.html
  and https://docs.mgnify.org/src/docs/mgnify-proteins-parquet-queries.html .


AGNOSTOS bulk mapping and source records:

- Permanent cache: `/netmnt/vast01/cbb01/tolstoy/AGNOSTOS_cache/`.
- `agnostos_metadata.py` downloads the 4,115,594,219-byte published original-data
  archive, Figshare file 23066858, verifies MD5
  `48a31fb687065f770bde4e4ecf855909`, and filters all six nested project tables.
  Published columns are project/sample/contig/gene (environmental) and
  genome/contig/gene (GTDB). DeepClust changes the first source separator from
  `tara|...` to `AGNOSTOS_tara_...`; preserve the terminal completeness suffix.
  Match complete identifiers exactly. All 4,923 requested proteins were found in
  this run. Metadata tables contain links, not nucleotide sequences.
- Run exports: `bulk_source_mapping.tsv`, `hits_with_source_mapping.tsv` (all
  original BLAST columns and full protein sequences), and
  `bulk_source_mapping.complete.json`. Found/not-found totals print on screen.
- `agnostos_source_contigs.py --wait-metadata` waits for that receipt, takes the
  source worker lock, and consumes the verified mappings. Existing downloaded
  proteins survive restarts. `contig_worker.launch.json` records the nohup command
  and PID. If stopping a worker during curl, terminate its verified process group
  so the child transfer cannot race a new writer. Curl resumes `.partial` assets;
  asset locks, source hashes and receipts prevent duplicate downloads.
- Tara source inventory:
  `https://ocean-microbiome.embl.de/data/TARA243.AssemblyGenePrediction/`.
  Select the exact `{sample}.assembly.tsv.gz`, not the gene table. After comment
  lines its header is `ContigID` / `Sequence`. The published MD5 list hashes the
  **uncompressed TSV**, not its gzip. Validate the entire table before publishing
  any extracted sequences. A live match for
  `AGNOSTOS_tara_TARA_004_DCM_0.22-1.6_C22527357_1_+_1_174_orf-1|-` retrieved the
  complete 563-bp contig; the 174-bp gene interval was not used as an extraction cut.
- Genomic GCA/GCF IDs resolve through NCBI's versioned assembly FTP directory and
  `md5checksums.txt` to the whole `_genomic.fna.gz`. Select exact FASTA IDs.
  UBA genomes are in the GTDB r86 bacterial and archaeal UBA bundles at
  `https://data.gtdb.ecogenomic.org/releases/release86/86.0/`; verify its published
  MD5 values and preserve genome identity when matching short contig names.
- GOS originals are **Sanger reads**, not assembled contigs (AGNOSTOS methods).
  Public iMicrobe data are available through CyVerse WebDAV:
  `https://data.cyverse.org/dav-anon/iplant/home/shared/imicrobe/projects/26/`.
  `CAM_PROJ_GOS.read.fa` is 21,029,114,037 bytes; a range probe verified real DNA.
  Read it once for all requested GOS proteins and label outputs
  `full_original_sanger_read`. A checked per-sample export had corrupt concatenated
  headers; reject empty records or oversized headers instead of reporting success.
- HMP's old advertised S3 bucket returned `AllAccessDisabled` in this session.
  ENA can provide newer assemblies by SRS -> BioSample -> analysis file, but the
  checked SRS018791 assembly used NODE IDs instead of the original AGNOSTOS
  identifiers. Reject incompatible reassemblies; matching a sample alone is not
  sufficient evidence for its original contig. OSD and Malaspina original source
  URLs are not yet verified. Keep these records explicitly unresolved until an
  exact original assembly is available. `--source-manifest` accepts verified
  `source,sample_id,url,format,md5` TSV overrides without modifying resolver code.
- Per-contig FASTAs, source URLs, original gene/header IDs and checksums persist in
  the source run's `state.sqlite`; `protein_to_contig.tsv`, `full_contigs.fna` and
  `status.json` are exported during the run and on completion. Qualified FASTA IDs
  retain the source sample to prevent collisions between identically named
  contigs in different assemblies. Metadata/source status files and
  `source_download_plan.json` are under the permanent cache. A completed pass with
  unresolved source assemblies is not complete retrieval.


User constraint for this AGNOSTOS retrieval (2026-11-05): use original source
assemblies and identifier/metadata mappings only. The user explicitly rejected
locating proteins by sequence in a newer assembly. Do not use sequence-based
remapping, homolog searches, or newer-assembly substitution as a fallback. The
SRS018791 alignment feasibility test was not imported into retrieval outputs.
`AGNOSTOS_cache/retrieval_policy.json` records these constraints. A preserved CFDE
HMP C2M2 metadata package provides original file IDs and checksums for all 385
requested HMP samples; `catalogue/HMP_original_assembly_manifest.tsv` lists the
candidate original files. Their DRS/download access still needs recovery. This
manifest does not itself establish which FASTAs contain full contigs versus other
nucleotide products; confirm the original collection/product before downloading.
