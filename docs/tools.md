# Retained tools

Retired probes and one-experiment launchers are listed in `script-review.json`.

| Tool | Purpose |
|---|---|
| `LOGAN.download_blast_representatives.py` | Download and checksum all six published DeepClust representative BLAST archive parts. |
| `LOGAN.download_centroids.py` | Download and checksum all five published DeepClust centroid FASTA parts. |
| `LOGAN.expand_diamond_hit_clusters.py` | Expand representative DIAMOND hits to cluster members, preserving every hit field. |
| `LOGAN.hash_centroids.py` | Stream split zstd FASTA into NR-compatible sorted unique SHA-256 gzip lists. |
| `LOGAN.inspect_deepclust.py` | Inspect the complete DeepClust representative annotation table without retaining decompressed data. |
| `LOGAN.reconstruct_blast_representatives.py` | Reconstruct the verified split DeepClust BLAST archive and validate DIAMOND access. |
| `LOGAN.search_representatives.py` | Wait for a validated representative BLAST database and run DIAMOND. |
| `LOGAN.verify_centroid_fasta.py` | Verify and count the downloaded centroid FASTA by streaming its split zstd parts. |
| `acquire_ranked_img_projects.py` | Ranked source-project acquisition utility; see the source memo before use. |
| `agnostos_metadata.py` | Cache the published AGNOSTOS original-data tables and map requested proteins. |
| `agnostos_source_contigs.py` | Retrieve complete AGNOSTOS source records using published original-data links. |
| `audit_img_restoration.py` | Audit required IMG project files without submitting restoration requests. |
| `build_img_metadata_search.py` | Build a general searchable IMG/GOLD snapshot, independent of any BLAST input. |
| `catalogue_deepclust_img.py` | Enumerate IMG project labels from every DeepClust sequence row, with resumable checkpoints. |
| `check_logan_accessions.py` | Check SRA run presence in a local LOGAN catalogue and optional live S3 objects. |
| `compare_img_project_lists.py` | Compare current public IMG datasets with identifiable DeepClust IMG project IDs. |
| `count_deepclust_sources.py` | Count source databases from every DeepClust sequence row, with resumable checkpoints. |
| `describe_img_hit_projects.py` | Export IMG hit-project descriptors from cached, official metadata. |
| `download_img_catalogue.py` | Cache public GOLD bulk exports and build an indexed IMG project metadata lookup. |
| `download_img_genome_list.py` | Export public IMG genome metadata using the current Genome Search table controls. |
| `export_nucleotide_hit_rows.py` | Attach nucleotide retrieval records to every original BLAST row without dropping failures. |
| `download_img_scaffolds.py` | Export mapped full IMG scaffolds directly, with validation, retries and common-cache persistence. |
| `run_img_mapped_downloads.py` | Run resumable direct-export checkpoint batches; HTTP exports use ten scaffolds and three configured workers. |
| `img_html_table.py` | Read paginated IMG JSON mapping tables from their HTML data-source controls. |
| `img_scaffold_export.py` | Validate full-scaffold FASTA and explicit missing-file responses. |
| `img_cached_contigs.py` | Extract full IMG contigs from the shared cache by exact protein/gene IDs. |
| `img_project_cache.py` | Persistent IMG project/file cache; downloaded content is checksum-addressed. |
| `img_scaffold_cache.py` | Release- and taxon-scoped cache of selected, validated full IMG scaffolds. |
| `img_scaffold_retrieval.py` | Prepare IMG Workspace batches, retrieve selected full scaffolds, or ingest exports. |
| `img_scaffold_web.py` | Follow IMG's own gene/scaffold links and full-DNA export controls. |
| `img_vr_cache.py` | Cache release-pinned IMG/VR metadata using JGI's grouped ZIP download API. |
| `jgi_download_metadata.py` | Cache public JGI project and file metadata in a local SQLite catalogue. |
| `jgi_token_refresh.py` | Renew an authorized JGI OAuth session and atomically publish its access token. |
| `jgi_zip_transport.py` | Retrieve a known JGI file through the official grouped ZIP download endpoint. |
| `launch_nucleotide_jobs.py` | Launch resumable, independent retrieval workers for every prepared source. |
| `manage_img_restoration.py` | Register, track, and cache the exact files in a prepared IMG download plan. |
| `map_novelfams_uhgg_gff.py` | Map exact UHGG gene IDs in NovelFams hits to original embedded-GFF contigs. |
| `merc_logan_tblastn.py` | Test one MERC or SRC protein against its SRA run's LOGAN nucleotide database. |
| `merge_img_catalogues.py` | Merge complete public IMG metadata exports, preserving all taxon IDs and validating project identity. |
| `metaclust_genbank.py` | Resolve Metaclust UniParc accessions through official GenBank protein links. |
| `metaclust_jgi.py` | Resolve legacy Metaclust JGI scaffold IDs to their original assembly files. |
| `metaclust_omrgc_contigs.py` | Retrieve original Tara scaffolds through the published OM-RGC v1 crosswalk. |
| `metaclust_omrgc_metadata.py` | Cache the original OM-RGC v1 identifier crosswalk for Metaclust retrieval. |
| `metaeuk_source_contigs.py` | Retrieve complete original Tara scaffolds for MetaEuk protein accessions. |
| `mgnify_bulk_mapping.py` | Resume a release metadata download, then index requested MGYP occurrences. |
| `mgv_cache.py` | Prepare a permanent MGV catalogue and retrieve full viral records by protein ID. |
| `ncbi_protein_links.py` | Strict parsing of official NCBI protein records and single-query IPG groups. |
| `nr_internal_id.py` | NR retrieval: internal mapping -> public mapping; internal DNA -> public DNA. |
| `nr_mapping_audit.py` | Audit NR nucleotide links, including WP proteins absent from IPG report rows. |
| `nucleotide_common.py` | Shared persistence and exact-record retrieval for per-source contig scripts. |
| `plan_img_downloads.py` | Prepare a deduplicated, sized GFF/FNA plan from the cached IMG file inventory. |
| `prepare_nucleotide_jobs.py` | Split expanded DIAMOND rows by protein source and prepare ranked retrieval tasks. |
| `protein_alphabets.py` | BLAST-compatible protein hash alphabets, shared with the original NR workflow. |
| `resolve_img_taxon_projects.py` | Resolve GOLD projects missing from string searches using verified IMG taxon IDs. |
| `retrieval_live_status.py` | Read current IMG queue/index and MGnify retrieval totals without changing state. |
| `retrieve_agnostos_contigs.py` | Retrieve full agnostos nucleotide records for the source-specific hit list. |
| `retrieve_gpd_contigs.py` | Retrieve full gpd nucleotide records for the source-specific hit list. |
| `retrieve_jgi_contigs.py` | Retrieve full jgi nucleotide records for the source-specific hit list. |
| `retrieve_merc_contigs.py` | Retrieve full merc nucleotide records for the source-specific hit list. |
| `retrieve_metaclust_contigs.py` | Retrieve full metaclust nucleotide records for the source-specific hit list. |
| `retrieve_metaeuk_contigs.py` | Retrieve full metaeuk nucleotide records for the source-specific hit list. |
| `retrieve_mgnify_contigs.py` | Retrieve full mgnify nucleotide records for the source-specific hit list. |
| `retrieve_mgv_contigs.py` | Retrieve full mgv nucleotide records for the source-specific hit list. |
| `retrieve_nov2m07a_contigs.py` | Retrieve full nov2m07a nucleotide records for the source-specific hit list. |
| `retrieve_novh3ahu_contigs.py` | Retrieve full novh3ahu nucleotide records for the source-specific hit list. |
| `retrieve_nr_contigs.py` | Retrieve full nr nucleotide records for the source-specific hit list. |
| `retrieve_src_contigs.py` | Retrieve full src nucleotide records for the source-specific hit list. |
| `retrieve_topaz_contigs.py` | Retrieve full topaz nucleotide records for the source-specific hit list. |
| `retry_img_file.py` | Retry one queued JGI source file, verifying and reusing the shared cache. |
| `script_config.py` | External CLI defaults and source-release metadata for DeepClust tools. |
| `search_img_metadata.py` | Search the general IMG/GOLD metadata snapshot using SQLite full-text search. |

IMG/VR full-cache tools:

| Tool | Purpose |
| --- | --- |
| `img_vr_full_cache.py` | Cache all pinned release assets, reusing verified metadata and identical source bytes. |
| `count_imgvr_membership.py` | Index official protein headers and count exact native-ID membership across DeepClust. |
| `imgvr_nucleotide_index.py` | Stream nucleotide gzip into BGZF/FAI/GZI and a UViG/scaffold metadata catalogue. |
| `imgvr_cached_contigs.py` | Retrieve exact cached nucleotide records in BLAST batches, preserving rows and provenance. |

`src/deepclust/fasta_fai_tee.cpp` is the compiled streaming FASTA-offset helper.
Build/extraction commands and sequence-kind boundaries are in [IMG/VR retrieval](imgvr-retrieval.md).

`retry_mgnify_errors.py` captures and retries only MGnify error tasks, safely merging
successes while the main worker runs. See [targeted recovery](../skills/deepclust-mgnify/references/error-recovery.md).

For missing MGnify release IDs, `probe_parquet_ids.py` checks exact accession
membership by fetching only candidate ID-column chunks. Supply an explicit
configuration JSON, an input TSV with numeric `protein_id`, and a persistent
output/cache directory. It validates source identity and byte ranges, hashes
cached chunks, journals completion and resumes without fetching sequence columns.
Include known-present controls; a portal 404 is not a substitute for this check.

`probe_mgnify_legacy.py` caches checksum-pinned official legacy TSVs and invokes
`scan_gzip_mgyp_ids.cpp` to preserve every exact matching original source row.
Compile the scanner with `g++ -O3 -std=c++17 ... -lz`, then pass its executable,
config, cache, numeric-ID input and output explicitly. The optional range-download
configuration enables `cache_http_ranges.py`; it supports a provisional contiguous
prefix seed, per-range checksums, out-of-order resume and mandatory provider MD5
validation before publication. Example settings live under `config/`; job paths
and the selected release are never implicit in these tools.

## Release inspection and authorized assembly searches

- `cache_release_files.py --config FILE --output DIRECTORY` acquires the pinned
  release inventory, validates source checksums and reuses verified files.
- `inspect_release_cache.py` retains explicitly classified metadata/DNA under an
  external policy and inventories discarded protein/profile/code components.
  Unknown files remain available for review.
- `assembly_tblastn.py --config FILE` builds/reuses a validated nucleotide BLAST
  database and extracts full candidate contigs. Source removal is an explicit
  configuration choice after successful validation.
- `assembly_tblastn_batch.py --config FILE` groups independent source samples,
  reuses successful receipts, reports per-sample failures and merges results with
  sample-scoped contig identifiers. It preserves all alignments and query proteins.

Example settings: `config/assembly-tblastn.example.json`,
`config/agnostos-full-release.example.json` and
`config/agnostos-retention.example.json`. Populate actual paths and source
identities outside the scripts; these templates do not choose an experiment.


`retrieve_img_requested_contigs.py --config FILE` matches only supplied protein
IDs against cached annotations, then reads complete parent records from the paired
nucleotide source files. It preserves hit columns, protein sequences, duplicate
rows and exact one-to-many source mappings. The cache is read-only. Configuration
provides `input`, `source_pairs`, `protein_column`, `cache` and `output` explicitly.

## End-to-end workflow and cache diagrams

The canonical report embeds `figures/query_to_contig_pairs.png` and
`figures/provider_cache_scheme.png`. The matching Graphviz `.dot` files are
editable source; SVG copies are retained for zooming. Regenerate explicitly:

```bash
dot -Kneato -n2 -Tpng -Gdpi=160 figures/query_to_contig_pairs.dot -o figures/query_to_contig_pairs.png
dot -Kneato -n2 -Tsvg figures/query_to_contig_pairs.dot -o figures/query_to_contig_pairs.svg
dot -Tpng -Gdpi=160 figures/provider_cache_scheme.dot -o figures/provider_cache_scheme.png
dot -Tsvg figures/provider_cache_scheme.dot -o figures/provider_cache_scheme.svg
```

`tools/render_project_report.py` embeds local Markdown image references while
preserving aspect ratio. Render the canonical Markdown into the same PDF path
with explicit input, output and font directory; inspect the resulting PDF pages.
The front sections distinguish implemented per-provider exports from the final
cross-provider linked-FASTA packaging contract.

The separate data-flow diagram is `figures/data_flow.dot`, with PNG, SVG and
standalone vector PDF outputs. Regenerate with `dot -Tpng -Gdpi=160`,
`dot -Tsvg`, or `dot -Tpdf`, passing the source and output paths explicitly.
It describes files/stores and labeled record flows, whereas
`query_to_contig_pairs.dot` is the numbered workflow overview.
