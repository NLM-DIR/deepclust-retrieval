# Code layout

Commands and helpers are grouped by purpose under `scripts/deepclust/`. The paths below are the maintained entry points; update external job configurations that still refer to the former root paths.

Register each thematic Python helper in `scripts/deepclust/layout.json` under its unique filename, with the path relative to `scripts/deepclust/`. The layout test checks this mapping against the checkout, including local untracked helpers.

## Repository at a glance

```text
deepclust-retrieval/
├── scripts/deepclust/
│   ├── acquisition/           Download and verify published DeepClust assets
│   ├── indexing/              DeepClust accession and cluster indexes
│   ├── hashing/               Sequence hashes and NR comparisons
│   ├── search/                DIAMOND, TBLASTN, cluster expansion and evaluation
│   ├── hmm/                   HMM scans, checkpoints and progress reporting
│   ├── retrieval/             Batch dispatch and consolidated outputs
│   ├── providers/             Database-specific access and cache implementations
│   ├── common/                Shared HTTP, configuration and persistence code
│   ├── audit/                 Completeness and provenance checks
│   ├── plots/                 Reproducible scientific figures
│   └── layout.json            Registry of maintained helper paths
├── src/deepclust/             Compiled streaming utilities
├── config/                    External configuration examples
├── tests/                     Fixtures and regression checks
├── tools/                     Documentation and report builders
├── docs/                      Human-readable procedures and report sources
├── reports/                   Master PDF, topic PDFs and validation PDF
├── figures/                   Figures and editable diagram sources
├── alignments/                Retained example alignments
├── data/project-evidence.json Consolidated statistics and result provenance
└── skills/                    Reusable procedures and provider investigation memos
```

Large databases, source metadata, indexes, sequence caches, credentials and job
outputs live outside the repository. Their paths are supplied through explicit
configuration. The repository stores the code and evidence needed to reproduce
and interpret results; it does not contain copies of the multi-terabyte data.

## Relocated command-line scripts

These paths replace the former repository-root commands. Existing external job configurations must be updated to use the paths below; no compatibility links are installed.

| Command | Current repository path |
|---|---|
| DeepClust download | `scripts/deepclust/acquisition/download_deepclust.py` |
| Verified archive extraction | `scripts/deepclust/acquisition/extract_verified.py` |
| Parquet length count | `scripts/deepclust/audit/count_parquet_lengths.py` |
| HMM scan resume | `scripts/deepclust/hmm/resume_hmmscan.py` |
| LOGAN protein search | `scripts/deepclust/providers/logan/search_logan_proteins.py` |
| Protein-to-nucleotide retrieval | `scripts/deepclust/retrieval/retrieve_nucleotides.py` |
| Protein-guided SRA assembly | `scripts/deepclust/search/assemble_sra_protein.py` |
| DIAMOND shard search | `scripts/deepclust/search/search_diamond_shards.py` |
| HMM shard search | `scripts/deepclust/search/search_hmm_shards.py` |

## Where to start

| Task | Entry point or guide |
|---|---|
| Retrieve nucleotide records from a list of protein IDs | [`scripts/deepclust/retrieval/retrieve_nucleotides.py`](../scripts/deepclust/retrieval/retrieve_nucleotides.py); see [workflow](workflow.md) |
| Retrieve only parent accessions and full scaffold lengths | Same command with `--mapping-only`; implementation in `retrieval/metadata_mapping.py` |
| Search DeepClust with DIAMOND | [`scripts/deepclust/search/search_diamond_shards.py`](../scripts/deepclust/search/search_diamond_shards.py) |
| Search with an HMM library | [`scripts/deepclust/search/search_hmm_shards.py`](../scripts/deepclust/search/search_hmm_shards.py) |
| Look up MGnify proteins in local release metadata | Build with `providers/mgnify/mgnify_first_scaffolds.py`; read with `mgnify_scaffold_index.py`; benchmark with `benchmark_mgnify_index.py` |
| Run or resume HMM searches | `hmm/`; see [HMM library procedure](../skills/deepclust-retrieval/references/search/hmm-library-scans.md) |
| Understand provider access and limitations | The matching directory under `providers/` and memo under `skills/deepclust-*/references/` |
| Read project results | [Report source](project-report.md), [master PDF](../reports/project_report.pdf), and [consolidated evidence](../data/project-evidence.json) |
| Review validation performed | [Validation description](img-retrieval-validation.md) and [validation PDF](../reports/img-retrieval-validation.pdf) |

The retrieval command separates provider routing from database-specific
access. `retrieval/` coordinates batches and exports results; `providers/` resolves
identifiers and uses persistent caches; `common/` supplies shared operations.
Provider-specific indexes belong with their provider, while general DeepClust
accession/cluster indexing belongs in `indexing/`.

Runtime settings and source releases remain in external JSON configuration.
Experiment inputs, paths and credentials must not become hardcoded script defaults.
Reusable methods belong in `docs/` and `skills/`; run-specific paths, counts and
completion receipts belong in the evidence record and external run directories.

## Script directory responsibilities

| Directory | Responsibility |
|---|---|
| `common/` | HTTP/cache primitives, shared retrieval records and external configuration |
| `acquisition/` | Published DeepClust downloads, reconstruction and verification |
| `indexing/` | Accession indexes, source counts and exact Parquet lookup |
| `hashing/` | Sequence alphabets, digest export/sort and NR set comparisons |
| `search/` | Cluster expansion, TBLASTN and representative/full-search evaluation |
| `hmm/` | HMM benchmarking, accession suffix preparation and progress reporting |
| `plots/` | Scientific PNG generation |
| `retrieval/` | Provider dispatch, input preparation and consolidated output |
| `audit/` | Cross-provider completeness and provenance audits |
| `providers/` | Provider-specific mapping, retrieval, authentication and cache management |

Provider directories: `img`, `imgvr`, `mgnify`, `agnostos`, `ncbi`, `metaclust`, `metaeuk`, `mgv`, `novelfams`, `logan`, and `catalogues` (GPD/TOPAZ).

C++ streaming utilities remain in `src/deepclust/`. Example jobs live in `config/`; fixtures in `tests/`; report builders in `tools/`. The shared `runtime_defaults.json` and `source_releases.json` retain their stable locations at `scripts/deepclust/`.

## Running helpers

```bash
python scripts/deepclust/hmm/report_hmm_progress.py --config /path/to/progress.json
python scripts/deepclust/providers/img/map_img_requested_proteins.py --config /path/to/mapping.json
```

`scripts/deepclust/layout.json` maps helper basenames to current relative paths. Dispatchers use `paths.script_path()` so provider moves do not silently select another route. Full old-to-new paths and removal reasons are in [the review](script-review.json). Update external launch configurations to the new paths before a future launch.

Frozen running-job copies, manifests and historical receipts are not rewritten. Future HMM Parquet jobs freeze the required package files into their own run directory and checksum them.

## Maintained helper inventory

### acquisition

| Helper | Purpose |
|---|---|
| [LOGAN.download_blast_representatives.py](../scripts/deepclust/acquisition/LOGAN.download_blast_representatives.py) | Download and checksum all six published DeepClust representative BLAST archive parts. |
| [LOGAN.download_centroids.py](../scripts/deepclust/acquisition/LOGAN.download_centroids.py) | Download and checksum all five published DeepClust centroid FASTA parts. |
| [LOGAN.inspect_deepclust.py](../scripts/deepclust/acquisition/LOGAN.inspect_deepclust.py) | Inspect the complete DeepClust representative annotation table without retaining decompressed data. |
| [LOGAN.reconstruct_blast_representatives.py](../scripts/deepclust/acquisition/LOGAN.reconstruct_blast_representatives.py) | Reconstruct the verified split DeepClust BLAST archive and validate DIAMOND access. |
| [LOGAN.verify_centroid_fasta.py](../scripts/deepclust/acquisition/LOGAN.verify_centroid_fasta.py) | Verify and count the downloaded centroid FASTA by streaming its split zstd parts. |

### audit

| Helper | Purpose |
|---|---|
| [analyze_shared_retrieval_gaps.py](../scripts/deepclust/audit/analyze_shared_retrieval_gaps.py) | Read-only MGnify, IMG and AGNOSTOS gap analysis for a shared-hit audit. |
| [audit_report_evidence.py](../scripts/deepclust/audit/audit_report_evidence.py) | Read saved DeepClust receipts and reconcile report counting units; no downloads. |
| [audit_shared_hit_retrieval.py](../scripts/deepclust/audit/audit_shared_hit_retrieval.py) | Audit cached nucleotide recovery for exact-accession shared search hits. |
| [build_result_manifest.py](../scripts/deepclust/audit/build_result_manifest.py) | Fingerprint explicitly configured result artifacts; never infer missing validation. |
| [cluster_sra_stat_profiles.py](../scripts/deepclust/audit/cluster_sra_stat_profiles.py) | Compare and cluster requested SRA runs using their STAT taxonomic profiles. |
| [compare_src_mgnify_runs.py](../scripts/deepclust/audit/compare_src_mgnify_runs.py) | One comparison of full DeepClust SRC run provenance with a pinned MGnify mapping. |
| [retrieval_live_status.py](../scripts/deepclust/audit/retrieval_live_status.py) | Read current IMG queue/index and MGnify retrieval totals without changing state. |
| [score_sra_stat_queries.py](../scripts/deepclust/audit/score_sra_stat_queries.py) | Score LOGAN run STAT profiles against query profiles in one accession-sorted source scan. |

### common

| Helper | Purpose |
|---|---|
| [cache_http_ranges.py](../scripts/deepclust/common/cache_http_ranges.py) | Cache a checksum-pinned public object using resumable verified byte ranges. |
| [cache_release_files.py](../scripts/deepclust/common/cache_release_files.py) | Download an explicit checksum-pinned release manifest with resumable ranges. |
| [inspect_release_cache.py](../scripts/deepclust/common/inspect_release_cache.py) | Retain explicitly classified release metadata/DNA; inventory discarded assets. |
| [nucleotide_common.py](../scripts/deepclust/common/nucleotide_common.py) | Shared persistence and exact-record retrieval for per-source contig scripts. |
| [paths.py](../scripts/deepclust/paths.py) | Resolve maintained helper paths without depending on their directory theme. |
| [script_config.py](../scripts/deepclust/common/script_config.py) | External CLI defaults and source-release metadata for DeepClust tools. |

### hashing

| Helper | Purpose |
|---|---|
| [LOGAN.hash_centroids.py](../scripts/deepclust/hashing/LOGAN.hash_centroids.py) | Stream split zstd FASTA into NR-compatible sorted unique SHA-256 gzip lists. |
| [export_reference_only_hashes.py](../scripts/deepclust/hashing/export_reference_only_hashes.py) | Export sorted reference hashes absent from a sorted DeepClust hash list. |
| [finish_hash_comparison.py](../scripts/deepclust/hashing/finish_hash_comparison.py) | Adopt an existing sorted-hash comparison without repeating its computation. |
| [hash_all_deepclust.py](../scripts/deepclust/hashing/hash_all_deepclust.py) | Resume dual SHA-256 hashing of every Parquet protein, then external sort. |
| [nr_category_compare.py](../scripts/deepclust/hashing/nr_category_compare.py) | Scan a pinned NR BLAST database against the explicit missing-IPG20 hash list. |
| [nr_category_inputs.py](../scripts/deepclust/hashing/nr_category_inputs.py) | Prepare a pinned taxonomy classifier and the supplied missing-hash index. |
| [protein_alphabets.py](../scripts/deepclust/hashing/protein_alphabets.py) | BLAST-compatible protein hash alphabets, shared with the original NR workflow. |
| [publish_nr_statistics.py](../scripts/deepclust/hashing/publish_nr_statistics.py) | Publish completed NR results into the repository's one consolidated stats file. |

### hmm

| Helper | Purpose |
|---|---|
| [analyze_model_pair_regions.py](../scripts/deepclust/hmm/analyze_model_pair_regions.py) | Batch analysis of exact model pairs using all reported HMM domain regions. |
| [benchmark_hmmscan.py](../scripts/deepclust/hmm/benchmark_hmmscan.py) | Bounded farm benchmark of hmmscan threading and model placement, without FASTA files. |
| [compare_hmm_run_progress.py](../scripts/deepclust/hmm/compare_hmm_run_progress.py) | Compare independent HMM runs by verified last-hit positions over one interval. |
| [plan_hmm_cluster_members.py](../scripts/deepclust/hmm/plan_hmm_cluster_members.py) | Count and independently audit cluster sizes, test streaming one cluster, and prepare the post-representative member scan. |
| [prepare_hmm_accession_suffix.py](../scripts/deepclust/hmm/prepare_hmm_accession_suffix.py) | Prepare an independent optimized hmmscan suffix run from an exact accession. |
| [report_hmm_progress.py](../scripts/deepclust/hmm/report_hmm_progress.py) | Snapshot HMM shard progress and compare with the previous requested report. |
| [sample_hmm_input.py](../scripts/deepclust/hmm/sample_hmm_input.py) | Briefly observe HMMER stdin reads; detach tracer without signalling HMMER. |

### indexing

| Helper | Purpose |
|---|---|
| [build_accession_index.py](../scripts/deepclust/indexing/build_accession_index.py) | Persistent exact accession lookup: streamed partitioning, sorted buckets, receipts. |
| [count_deepclust_sources.py](../scripts/deepclust/indexing/count_deepclust_sources.py) | Count source databases from every DeepClust sequence row, with resumable checkpoints. |
| [probe_parquet_ids.py](../scripts/deepclust/indexing/probe_parquet_ids.py) | Resume exact ID membership checks using only necessary remote Parquet columns. |
| [retry_accession_sort.py](../scripts/deepclust/indexing/retry_accession_sort.py) | Retry explicitly listed failed buckets with a memory preflight and no repartitioning. |

### plots

| Helper | Purpose |
|---|---|
| [fit_mgnify_scaffold_length_tail.py](../scripts/deepclust/plots/fit_mgnify_scaffold_length_tail.py) | Fit and draw the declining tails of saved MGnify length histograms without repeating database queries. |
| [plot_cluster_member_scores.py](../scripts/deepclust/plots/plot_cluster_member_scores.py) | Extract an entire indexed cluster, score all members exhaustively, and plot best-HSP scores. |
| [plot_hit_distributions.py](../scripts/deepclust/plots/plot_hit_distributions.py) | Plot original search-hit distributions from an explicit external configuration. |
| [plot_hmm_exact_pair_graph.py](../scripts/deepclust/plots/plot_hmm_exact_pair_graph.py) | Plot the exact-two-model groups already counted in consolidated evidence. |
| [plot_hmm_model_scores.py](../scripts/deepclust/plots/plot_hmm_model_scores.py) | Plot per-model sequence bit scores from live hmmscan or validated merged hits. |
| [plot_hmm_model_trees.py](../scripts/deepclust/plots/plot_hmm_model_trees.py) | Actual-model containment forest and Jaccard maximum spanning tree. |
| [plot_img_model_lengths.py](../scripts/deepclust/plots/plot_img_model_lengths.py) | Select IMG model hits, batch-map their union, and plot full scaffold lengths. |
| [plot_img_project_lengths.py](../scripts/deepclust/plots/plot_img_project_lengths.py) | Plot complete project counts from IMG's native scaffold-length statistics. |
| [plot_img_scaffold_lengths.py](../scripts/deepclust/plots/plot_img_scaffold_lengths.py) | Plot saved official full-scaffold lengths using an explicit configuration. |
| [plot_mgnify_all_model_lengths.py](../scripts/deepclust/plots/plot_mgnify_all_model_lengths.py) | Batch full-hit MGnify scaffold lengths across models, with shared contig reads. |
| [plot_phage_integrase_scaffold_lengths.py](../scripts/deepclust/plots/plot_phage_integrase_scaffold_lengths.py) | One-time MGnify representative-hit analysis: load the model's complete protein list into an in-memory request table, query SQLite once, and save a log-log scaffold-length histogram counting each protein–scaffold link. |
| [plot_query_coverage_distribution.py](../scripts/deepclust/plots/plot_query_coverage_distribution.py) | Plot all HSP query-coverage percentages from a verified DIAMOND result. |
| [plot_query_hit_pileups.py](../scripts/deepclust/plots/plot_query_hit_pileups.py) | Compare hit coverage cutoffs and query-span significance using saved hits. |
| [plot_representative_cutoff_recovery.py](../scripts/deepclust/plots/plot_representative_cutoff_recovery.py) | Measure representative-only recovery across configured E-value cutoffs and plot it. |
| [plot_src_best_contig_evalues.py](../scripts/deepclust/plots/plot_src_best_contig_evalues.py) | Plot best-HSP E-values with query-coverage stacks and a separate zero category. |
| [prepare_model_mgnify_requests.py](../scripts/deepclust/plots/prepare_model_mgnify_requests.py) | Select the requested full-hit model batches in one pass; no database query. |

### providers/agnostos

| Helper | Purpose |
|---|---|
| [agnostos_metadata.py](../scripts/deepclust/providers/agnostos/agnostos_metadata.py) | Cache the published AGNOSTOS original-data tables and map requested proteins. |
| [agnostos_source_contigs.py](../scripts/deepclust/providers/agnostos/agnostos_source_contigs.py) | Retrieve complete AGNOSTOS source records using published original-data links. |
| [retrieve_agnostos_contigs.py](../scripts/deepclust/providers/agnostos/retrieve_agnostos_contigs.py) | Retrieve full agnostos nucleotide records for the source-specific hit list. |
| [smags_metadata.py](../scripts/deepclust/providers/agnostos/smags_metadata.py) | Exact SMAGs GFF relationships for AGNOSTOS Tara protein IDs. |

### providers/catalogues

| Helper | Purpose |
|---|---|
| [retrieve_gpd_contigs.py](../scripts/deepclust/providers/catalogues/retrieve_gpd_contigs.py) | Retrieve full gpd nucleotide records for the source-specific hit list. |
| [retrieve_topaz_contigs.py](../scripts/deepclust/providers/catalogues/retrieve_topaz_contigs.py) | Retrieve full topaz nucleotide records for the source-specific hit list. |
| [topaz_osf_inventory.py](../scripts/deepclust/providers/catalogues/topaz_osf_inventory.py) | Refresh a shared TOPAZ MAG-file inventory using observed OSF folder links. |
| [topaz_osf_resolve.py](../scripts/deepclust/providers/catalogues/topaz_osf_resolve.py) | Check requested TOPAZ IDs against original OSF annotations; retain shared evidence. |

### providers/img

| Helper | Purpose |
|---|---|
| [acquire_ranked_img_projects.py](../scripts/deepclust/providers/img/acquire_ranked_img_projects.py) | Acquire ranked IMG projects in explicit batches, reusing verified cached source files. |
| [audit_img_restoration.py](../scripts/deepclust/providers/img/audit_img_restoration.py) | Audit required IMG project files without submitting restoration requests. |
| [backfill_img_protein_names.py](../scripts/deepclust/providers/img/backfill_img_protein_names.py) | Politely backfill official names for cached IMG identities with durable resume. |
| [benchmark_img_mapping.py](../scripts/deepclust/providers/img/benchmark_img_mapping.py) | Benchmark configured IMG mapping concurrency against verified relationships. |
| [benchmark_img_scaffold_download.py](../scripts/deepclust/providers/img/benchmark_img_scaffold_download.py) | Compare configured export concurrency using real pending downloads, then continue. |
| [build_img_metadata_search.py](../scripts/deepclust/providers/img/build_img_metadata_search.py) | Build a general searchable IMG/GOLD snapshot, independent of any BLAST input. |
| [cache_img_protein_names.py](../scripts/deepclust/providers/img/cache_img_protein_names.py) | Import names from saved official IMG table responses without HTTP or remapping. |
| [catalogue_deepclust_img.py](../scripts/deepclust/providers/img/catalogue_deepclust_img.py) | Enumerate IMG project labels from every DeepClust sequence row, with resumable checkpoints. |
| [compare_img_project_lists.py](../scripts/deepclust/providers/img/compare_img_project_lists.py) | Compare current public IMG datasets with identifiable DeepClust IMG project IDs. |
| [describe_img_hit_projects.py](../scripts/deepclust/providers/img/describe_img_hit_projects.py) | Export IMG hit-project descriptors from cached, official metadata. |
| [download_img_catalogue.py](../scripts/deepclust/providers/img/download_img_catalogue.py) | Cache public GOLD bulk exports and build an indexed IMG project metadata lookup. |
| [download_img_genome_list.py](../scripts/deepclust/providers/img/download_img_genome_list.py) | Export public IMG genome metadata using the current Genome Search table controls. |
| [download_img_scaffolds.py](../scripts/deepclust/providers/img/download_img_scaffolds.py) | Export explicitly mapped full IMG scaffolds directly into the shared cache. |
| [img_batch_mapping.py](../scripts/deepclust/providers/img/img_batch_mapping.py) | Read requested protein-to-scaffold relationships from IMG's expanded table. |
| [img_cached_contigs.py](../scripts/deepclust/providers/img/img_cached_contigs.py) | Extract full IMG contigs from the shared cache by exact protein/gene IDs. |
| [img_cached_sequences.py](../scripts/deepclust/providers/img/img_cached_sequences.py) | Read verified full scaffolds from existing project-cache offsets. |
| [img_contig_cache.py](../scripts/deepclust/providers/img/img_contig_cache.py) | Shared full-scaffold nucleotide objects, independent of retrieval batches. |
| [img_file_selection.py](../scripts/deepclust/providers/img/img_file_selection.py) | Select CDS annotations and matching full assemblies before considering readiness. |
| [img_html_table.py](../scripts/deepclust/providers/img/img_html_table.py) | Read IMG paginated JSON tables from their HTML data-source controls. |
| [img_mapping_cache.py](../scripts/deepclust/providers/img/img_mapping_cache.py) | Permanent, provenance-preserving IMG protein-to-nucleotide relationships. |
| [img_local_metadata.py](../scripts/deepclust/providers/img/img_local_metadata.py) | Batch exact-ID lookups in the configured IMG export and cache unambiguous protein-to-scaffold relationships. |
| [img_missing_fasta.py](../scripts/deepclust/providers/img/img_missing_fasta.py) | Durable reports for explicit per-scaffold missing-FASTA provider responses. |
| [img_parallel_mapping.py](../scripts/deepclust/providers/img/img_parallel_mapping.py) | Bounded read-only IMG mapping with independent HTTP sessions per thread. |
| [img_project_cache.py](../scripts/deepclust/providers/img/img_project_cache.py) | Persistent IMG project/file cache; downloaded content is checksum-addressed. |
| [img_project_statistics.py](../scripts/deepclust/providers/img/img_project_statistics.py) | Read and validate project-wide IMG scaffold counts and native length bins. |
| [img_request_retry.py](../scripts/deepclust/providers/img/img_request_retry.py) | External IMG retry settings and sanitized request-event logging. |
| [img_scaffold_cache.py](../scripts/deepclust/providers/img/img_scaffold_cache.py) | Release- and taxon-scoped cache of selected, validated full IMG scaffolds. |
| [img_scaffold_export.py](../scripts/deepclust/providers/img/img_scaffold_export.py) | Validate full-scaffold DNA exports and explicit missing-file responses. |
| [img_scaffold_export_worker.py](../scripts/deepclust/providers/img/img_scaffold_export_worker.py) | One bounded, read-only full-scaffold export in an isolated HTTP process. |
| [img_scaffold_retrieval.py](../scripts/deepclust/providers/img/img_scaffold_retrieval.py) | Prepare IMG Workspace batches, retrieve selected full scaffolds, or ingest exports. |
| [img_scaffold_web.py](../scripts/deepclust/providers/img/img_scaffold_web.py) | Follow IMG's own gene/scaffold links and full-DNA export controls. |
| [jgi_download_metadata.py](../scripts/deepclust/providers/img/jgi_download_metadata.py) | Cache public JGI project and file metadata in a local SQLite catalogue. |
| [jgi_token_refresh.py](../scripts/deepclust/providers/img/jgi_token_refresh.py) | Renew an authorized JGI OAuth session and atomically publish its access token. |
| [jgi_zip_transport.py](../scripts/deepclust/providers/img/jgi_zip_transport.py) | Retrieve a known JGI file through the official grouped ZIP download endpoint. |
| [manage_img_restoration.py](../scripts/deepclust/providers/img/manage_img_restoration.py) | Register, track, and cache the exact files in a prepared IMG download plan. |
| [map_img_requested_proteins.py](../scripts/deepclust/providers/img/map_img_requested_proteins.py) | Map an explicit protein list into the permanent cache without cart mutations. |
| [merge_img_catalogues.py](../scripts/deepclust/providers/img/merge_img_catalogues.py) | Merge complete public IMG metadata exports, preserving all taxon IDs and validating project identity. |
| [plan_img_downloads.py](../scripts/deepclust/providers/img/plan_img_downloads.py) | Prepare a deduplicated, sized GFF/FNA plan from the cached IMG file inventory. |
| [recover_img_project_scaffolds.py](../scripts/deepclust/providers/img/recover_img_project_scaffolds.py) | Recover explicit IMG scaffolds from checksum-pinned original project FASTAs. |
| [repair_img_project_indexes.py](../scripts/deepclust/providers/img/repair_img_project_indexes.py) | Acquire explicit IMG sources and retrieve only requested proteins’ full contigs. |
| [resolve_img_taxon_projects.py](../scripts/deepclust/providers/img/resolve_img_taxon_projects.py) | Resolve GOLD projects missing from string searches using verified IMG taxon IDs. |
| [retrieve_img_batch.py](../scripts/deepclust/providers/img/retrieve_img_batch.py) | Resumable requested-protein IMG mapping, cache reuse, direct retrieval and report. |
| [retrieve_img_online_contigs.py](../scripts/deepclust/providers/img/retrieve_img_online_contigs.py) | Resolve supplied IMG proteins through official pages with bounded transient retries. |
| [retrieve_img_requested_contigs.py](../scripts/deepclust/providers/img/retrieve_img_requested_contigs.py) | Retrieve full IMG contigs for supplied protein IDs by scanning cached sources. |
| [retry_img_file.py](../scripts/deepclust/providers/img/retry_img_file.py) | Retry one queued JGI source file, verifying and reusing the shared cache. |
| [run_img_mapped_downloads.py](../scripts/deepclust/providers/img/run_img_mapped_downloads.py) | Download explicit mapped scaffolds in bounded batches without reading a cart. |
| [search_img_metadata.py](../scripts/deepclust/providers/img/search_img_metadata.py) | Search the general IMG/GOLD metadata snapshot using SQLite full-text search. |

### providers/imgvr

| Helper | Purpose |
|---|---|
| [acquire_imgvr_parent_projects.py](../scripts/deepclust/providers/imgvr/acquire_imgvr_parent_projects.py) | Acquire complete IMG projects for explicit IMG/VR parent-scaffold mappings. |
| [count_imgvr_membership.py](../scripts/deepclust/providers/imgvr/count_imgvr_membership.py) | Index official IMG/VR protein headers and count exact IDs in DeepClust. |
| [img_vr_cache.py](../scripts/deepclust/providers/imgvr/img_vr_cache.py) | Cache release-pinned IMG/VR metadata using JGI's grouped ZIP download API. |
| [img_vr_full_cache.py](../scripts/deepclust/providers/imgvr/img_vr_full_cache.py) | Cache complete pinned IMG/VR release files, reusing verified metadata and identical source bytes. |
| [imgvr_cached_contigs.py](../scripts/deepclust/providers/imgvr/imgvr_cached_contigs.py) | Cache-only batch IMG gene -> IMG/VR UViG -> nucleotide FASTA retrieval. |
| [imgvr_nucleotide_index.py](../scripts/deepclust/providers/imgvr/imgvr_nucleotide_index.py) | Build a release-pinned BGZF/FAI nucleotide cache for IMG/VR; no plain FASTA retained. |

### providers/logan

| Helper | Purpose |
|---|---|
| [check_logan_accessions.py](../scripts/deepclust/providers/logan/check_logan_accessions.py) | Check SRA run presence in a local LOGAN catalogue and optional live S3 objects. |
| [merc_logan_tblastn.py](../scripts/deepclust/providers/logan/merc_logan_tblastn.py) | Test one protein against a documented SRA run's LOGAN nucleotide database. |
| [revalidate_current_contigs.py](../scripts/deepclust/providers/logan/revalidate_current_contigs.py) | Recheck original LOGAN proteins against streamed current contigs and report predicted ORF candidates. |
| [retrieve_merc_contigs.py](../scripts/deepclust/providers/logan/retrieve_merc_contigs.py) | Retrieve full merc nucleotide records for the source-specific hit list. |
| [retrieve_src_contigs.py](../scripts/deepclust/providers/logan/retrieve_src_contigs.py) | Retrieve full src nucleotide records for the source-specific hit list. |
| [search_logan_proteins.py](../scripts/deepclust/providers/logan/search_logan_proteins.py) | Plan and run same-run LOGAN protein searches using shared databases. |

### providers/metaclust

| Helper | Purpose |
|---|---|
| [metaclust_genbank.py](../scripts/deepclust/providers/metaclust/metaclust_genbank.py) | Resolve Metaclust UniParc accessions through official GenBank protein links. |
| [metaclust_img_mapping.py](../scripts/deepclust/providers/metaclust/metaclust_img_mapping.py) | Exact Metaclust AA -> project protein FASTA -> verified IMG original scaffold. |
| [metaclust_jgi.py](../scripts/deepclust/providers/metaclust/metaclust_jgi.py) | Resolve legacy Metaclust JGI scaffold IDs to their original assembly files. |
| [metaclust_omrgc_contigs.py](../scripts/deepclust/providers/metaclust/metaclust_omrgc_contigs.py) | Retrieve original Tara scaffolds through the published OM-RGC v1 crosswalk. |
| [metaclust_omrgc_metadata.py](../scripts/deepclust/providers/metaclust/metaclust_omrgc_metadata.py) | Cache the original OM-RGC v1 identifier crosswalk for Metaclust retrieval. |
| [retrieve_metaclust_contigs.py](../scripts/deepclust/providers/metaclust/retrieve_metaclust_contigs.py) | Retrieve full metaclust nucleotide records for the source-specific hit list. |

### providers/metaeuk

| Helper | Purpose |
|---|---|
| [metaeuk_source_contigs.py](../scripts/deepclust/providers/metaeuk/metaeuk_source_contigs.py) | Retrieve complete original Tara scaffolds for MetaEuk protein accessions. |
| [retrieve_metaeuk_contigs.py](../scripts/deepclust/providers/metaeuk/retrieve_metaeuk_contigs.py) | Retrieve full metaeuk nucleotide records for the source-specific hit list. |

### providers/mgnify

| Helper | Purpose |
|---|---|
| [audit_mgnify_occurrences.py](../scripts/deepclust/providers/mgnify/audit_mgnify_occurrences.py) | Compare every requested MGnify occurrence with persisted full-contig links. |
| [index_mgnify_cached_assemblies.py](../scripts/deepclust/providers/mgnify/index_mgnify_cached_assemblies.py) | Inventory all reusable MGnify assembly FASTA indexes from cached receipts. |
| [index_mgnify_legacy_headers.py](../scripts/deepclust/providers/mgnify/index_mgnify_legacy_headers.py) | Index original MGYP gene headers from checksum-verified historical exports. |
| [mgnify_assembly_index.py](../scripts/deepclust/providers/mgnify/mgnify_assembly_index.py) | Lossless indexed historical protein-to-assembly lists, batch lookup and validated archive retirement. |
| [mgnify_sqlite_index.py](../scripts/deepclust/providers/mgnify/mgnify_sqlite_index.py) | Convert sorted metadata into a validated two-table SQLite index; deduplicate links and perform batch lookup. |
| [mgnify_scaffold_index.py](../scripts/deepclust/providers/mgnify/mgnify_scaffold_index.py) | Build and batch-query normalized protein links and scaffold routing tables. |
| [mgnify_first_scaffolds.py](../scripts/deepclust/providers/mgnify/mgnify_first_scaffolds.py) | One source scan: bitmap-select first scaffold rows, retain all protein links, then sort both compressed tables in parallel. |
| [mgnify_global_index.py](../scripts/deepclust/providers/mgnify/mgnify_global_index.py) | Index all protein IDs to original metadata blocks without copying scaffold fields. |
| [benchmark_mgnify_index.py](../scripts/deepclust/providers/mgnify/benchmark_mgnify_index.py) | Benchmark completed index lookups and verify returned source metadata. |
| [mgnify_bulk_mapping.py](../scripts/deepclust/providers/mgnify/mgnify_bulk_mapping.py) | Resume a release metadata download, then index requested MGYP occurrences. |
| [probe_mgnify_legacy.py](../scripts/deepclust/providers/mgnify/probe_mgnify_legacy.py) | Cache checksum-pinned MGnify legacy TSVs and scan exact protein IDs. |
| [recover_mgnify_legacy_cached.py](../scripts/deepclust/providers/mgnify/recover_mgnify_legacy_cached.py) | Recover full cached MGnify parents from exact historical contig identifiers. |
| [retrieve_mgnify_contigs.py](../scripts/deepclust/providers/mgnify/retrieve_mgnify_contigs.py) | Retrieve full mgnify nucleotide records for the source-specific hit list. |
| [retry_mgnify_errors.py](../scripts/deepclust/providers/mgnify/retry_mgnify_errors.py) | Recover an explicit MGnify task snapshot without resetting unrelated tasks. |

### providers/mgv

| Helper | Purpose |
|---|---|
| [mgv_cache.py](../scripts/deepclust/providers/mgv/mgv_cache.py) | Prepare a permanent MGV catalogue and retrieve full viral records by protein ID. |
| [retrieve_mgv_contigs.py](../scripts/deepclust/providers/mgv/retrieve_mgv_contigs.py) | Retrieve full mgv nucleotide records for the source-specific hit list. |

### providers/ncbi

| Helper | Purpose |
|---|---|
| [ncbi_protein_links.py](../scripts/deepclust/providers/ncbi/ncbi_protein_links.py) | Strict parsing of official NCBI protein records and single-query IPG groups. |
| [nr_internal_id.py](../scripts/deepclust/providers/ncbi/nr_internal_id.py) | NR retrieval: public IPG first, then internal mapping; retain their union. |
| [nr_mapping_audit.py](../scripts/deepclust/providers/ncbi/nr_mapping_audit.py) | Audit NR nucleotide links, including WP proteins absent from IPG report rows. |
| [retrieve_nr_contigs.py](../scripts/deepclust/providers/ncbi/retrieve_nr_contigs.py) | Public-only NR retrieval for environments without the internal ID interface. |

### providers/novelfams

| Helper | Purpose |
|---|---|
| [map_novelfams_uhgg_gff.py](../scripts/deepclust/providers/novelfams/map_novelfams_uhgg_gff.py) | Map exact UHGG gene IDs in NovelFams hits to original embedded-GFF contigs. |
| [novelfams_metadata.py](../scripts/deepclust/providers/novelfams/novelfams_metadata.py) | Cache explicitly selected NovelFams Zenodo assets with published MD5 checks. |
| [retrieve_nov2m07a_contigs.py](../scripts/deepclust/providers/novelfams/retrieve_nov2m07a_contigs.py) | Retrieve full nov2m07a nucleotide records for the source-specific hit list. |
| [retrieve_novh3ahu_contigs.py](../scripts/deepclust/providers/novelfams/retrieve_novh3ahu_contigs.py) | Retrieve full novh3ahu nucleotide records for the source-specific hit list. |

### retrieval

| Helper | Purpose |
|---|---|
| [export_nucleotide_hit_rows.py](../scripts/deepclust/retrieval/export_nucleotide_hit_rows.py) | Attach nucleotide retrieval records to every original BLAST row without dropping failures. |
| [launch_nucleotide_jobs.py](../scripts/deepclust/retrieval/launch_nucleotide_jobs.py) | Launch resumable, independent retrieval workers for every prepared source. |
| [metadata_mapping.py](../scripts/deepclust/retrieval/metadata_mapping.py) | Batch protein-to-parent accession and length retrieval without downloading DNA. |
| [prepare_nucleotide_jobs.py](../scripts/deepclust/retrieval/prepare_nucleotide_jobs.py) | Split expanded DIAMOND rows by protein source and prepare ranked retrieval tasks. |

### search

| Helper | Purpose |
|---|---|
| [LOGAN.expand_diamond_hit_clusters.py](../scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py) | Expand representative DIAMOND or HMMER hits, preserving fields and complete member sequences. |
| [LOGAN.search_representatives.py](../scripts/deepclust/search/LOGAN.search_representatives.py) | Wait for a validated representative BLAST database and run DIAMOND. |
| [assembly_tblastn.py](../scripts/deepclust/search/assembly_tblastn.py) | Run an explicitly configured protein batch against a cached source assembly. |
| [assembly_tblastn_batch.py](../scripts/deepclust/search/assembly_tblastn_batch.py) | Download verified source assemblies, cache BLAST DBs, and run sample batches. |
| [compare_direct_only_accessions.py](../scripts/deepclust/search/compare_direct_only_accessions.py) | Resolve direct-only hit accessions against a complete index, preserving hit rows. |
| [compare_hit_sequence_duplicates.py](../scripts/deepclust/search/compare_hit_sequence_duplicates.py) | Verify equal-statistic DIAMOND hits by full sequence, retaining original rows. |
| [diagnose_filtered_only_hits.py](../scripts/deepclust/search/diagnose_filtered_only_hits.py) | Rerun filtered-only proteins from the original BLAST database without an effective E-value cutoff. |
| [evaluate_representative_search.py](../scripts/deepclust/search/evaluate_representative_search.py) | Evaluate one query's representative expansion against its completed full search. |
| [refine_expanded_hits.py](../scripts/deepclust/search/refine_expanded_hits.py) | Score every expanded member at the full-search cutoff and compare both sides. |
| [refresh_merged_comparison.py](../scripts/deepclust/search/refresh_merged_comparison.py) | Compare a revised merge using cached full sequences and verified replay sequences. |
| [replay_search_context.py](../scripts/deepclust/search/replay_search_context.py) | Replay original DIAMOND shard commands with explicitly configured diagnostic options. |
| [rescore_sequence_subset.py](../scripts/deepclust/search/rescore_sequence_subset.py) | Rescore exact selected protein sequences independently, preserving full search-space size. |
| [summarize_search_context.py](../scripts/deepclust/search/summarize_search_context.py) | Validate shard replays and compare recovered proteins with the saved member filter. |
