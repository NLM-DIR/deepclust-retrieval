# Installation and reusable workflow

## Software and data are separate

Install this repository's requirements, DIAMOND with BLAST support and BLAST+.
The upstream cluster lookup software is
[drostlab/deepclust_dataretrieval](https://github.com/drostlab/deepclust_dataretrieval),
tested at commit `b406fec8460d8044697c057bcb8c34f63549d98e`.
DuckDB **1.5.6** is pinned because the upstream code uses an API removed in 2.0.
This repository does not vendor upstream software or the DeepClust data.

The [publisher's inventory](https://objectstore.hpccloud.mpcdf.mpg.de/deepclust/index.html)
provides checksummed archives. `download_deepclust.py DATA_DIRECTORY --dry-run`
plans them, and `--extract` performs validated streaming extraction. Its external
settings are in `config/downloader.json`; `--config FILE` overrides them. Record
sizes and available storage before a full acquisition.

Representative BLAST volumes, representative FASTA and the all-member database
are different assets. Split `.zst.000`, `.001`, etc. archives are pieces of a
single compressed stream: concatenate in order before decompression. They are
not independent BLAST volumes. The `.pal` alias lists the actual searchable
volumes; the SGE shard launcher reads that alias rather than guessing filenames.

## Search and cluster expansion

1. Validate the representative database and query FASTA.
2. Copy `config/shard-search.example.json` to an external job config and fill in
   query, database, output paths, executables and scheduler settings.
3. Run `python search_diamond_shards.py submit --config /path/to/job.json`.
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
python scripts/deepclust/prepare_nucleotide_jobs.py \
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
python scripts/deepclust/launch_nucleotide_jobs.py \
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
with public fallbacks. IMG uses the verified **Expanded Gene List → JSON table** batch route for
known-taxon proteins, with saved relationships checked first. Use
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
