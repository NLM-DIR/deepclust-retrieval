---
name: deepclust-retrieval
description: Find DeepClust clusters, retrieve protein clusters and nucleotide contigs, prepare sequence-search databases, and build S_EVE motif-filtered alignments and trees.
---

Before running any workflow, first read the applicable skills and inspect and reuse the existing scripts and documented procedures.

Use only the target database the user explicitly names or approves for the current search. If the database is unspecified, ask which database to use and wait for the answer before running the search. Ask again before adding or substituting a database, including Swiss-Prot. Approval of an E-value or a request for the best possible annotation does not authorize a database choice.

Use the E-value the user specifies. If the user leaves it open, choose an E-value appropriate to the search and state the value and reason. Database selection still requires the user’s explicit approval.

# DeepClust retrieval

## Confirm where to run jobs

Before starting a new analysis, assembly, or retry, ask the user where to run it unless the user has already specified the location for that exact job. State the chosen host or farm queue and verify it before launching. A previously used host, farm exception, or available resource is never a default for another job.

If the requested host is unavailable, access is denied, or resources are insufficient, report the blocker. Ask again before switching hosts or submitting to a farm, even if a different location was approved earlier. Never silently fall back. A request to try a specific host supersedes earlier location choices. Keep separate workflows on their own explicitly approved hosts.

## Stream SRA reads during recruitment

For SRA read recruitment, pass the run accession to a streaming reader and pipe reads directly into the mapper. Disable persistent SRA caching for the job. Keep the requested recruited reads and both mates of selected pairs. Do not stage a whole run as an SRA, SRA Lite or FASTQ file, including temporary copies. Do not prefetch a run or download it to verify a checksum. Only an explicit request for a particular file or integrity check authorizes that operation.

Before launching a saved workflow, check the code path for automatic downloads and checksum gates. If direct streaming fails, report the failure and ask before switching to a disk-based approach. Check the reader and mapper exit statuses and report how many reads or pairs were processed and retained.

## Remote LOGAN retrieval

For LOGAN retrieval and run-level TBLASTN, read the requested release directly from the remote LOGAN source on each new request. Do not read from or populate a persistent local LOGAN cache. Retain requested full contigs, their source identifiers and the search results in the job output. For run-level TBLASTN, stream the requested S3 object through zstd decompression into TBLASTN with `-subject -`. Check the exit status of the S3 transfer, decompressor and TBLASTN before reporting results. For LOGAN50 c1.0 protein IDs, `scripts/deepclust/providers/logan/retrieve_logan50_contigs.py` streams by default. Supply `--fasta` and `--mapping`. A job-local `--checkpoint` is optional for resuming an interrupted retrieval. For a whole-run search, process every contig in the selected remote run.

Do not run integrity checks unless the user explicitly requests them. Downloading
or processing data does not itself authorize an integrity check.

## BFVD v3

For BFVD v3 protein sequences, A20 hashes and website cluster assignments,
read [the BFVD v3 analysis reference](references/projects/bfvd-v3.md). It cites the
November 2026 publication and distinguishes BFVD metadata, website clusters,
and source-protein mappings.

For current UniProtKB status, including inactive, deleted and merged entries,
use [the batch accession-status reference](references/projects/uniprot-accession-status.md).

## COG membership through MCP

When `mcp__COG` is available, use `get_database_info` for release provenance,
`get_cog` for a family definition and `get_cog_members` for its assignments.
Page through `next_offset`, preserve the full membership rows and separately
count distinct exact protein IDs. Membership rows do not include FASTA
sequences; retrieve those separately from a protein source when requested and
report accession-level misses. For COG trees and neighborhoods, use the
[COG workflow](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/cog-mcp.md); supply the COG ID, sequences or existing
tree data, paths, and analysis settings explicitly. Use the best-hit tree when
requested; it is distinct from the FastME phylogram.

## Compute location and long-running processes

Follow the host confirmation rule above. Launch long-running processes with `nohup`, explicit durable log paths and a recorded PID, so they continue after the connection closes. Do not rely on a connection-owned foreground session. Report the process, log and startup state.

## S_EVE motif-filtered trees

For the S_fiordicum_EVE (S_EVE) master alignment and tree, retain the master and include only protein rows whose query-projected positions 116–119 match `[^-]D[DN][^-]` (xD[DN]x; each x is a non-gap residue). Remove lowercase A3M insertions before reading query positions. Apply this rule to both existing and newly added proteins before rebuilding the full tree; record each row's motif decision. Do not treat absence of motif coverage as a pass. The 186-residue master's window is GDNQ. When the user requests I_EVE itself as a second query, retain and label it explicitly even if its alignment does not cover the motif; the motif rule continues to apply to protein hits. Reuse the existing S_EVE alignment, motif and tree scripts. This is specific to this project and does not change unrelated searches or query alignments.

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

## First requirement: efficient batch processing

Design and validate this workflow for thousands of protein IDs and scaffold
sequences. Group provider requests, bound concurrency, and record per-item errors.
For LOGAN, group the queries by run and stream each run from the remote release;
a successful one-protein example is not sufficient. Follow the
[batch-first contract](references/batch-protocol.md#first-requirement-efficient-batch-processing).


## Check connectivity before interpreting lookup failures

Before a live provider lookup, verify that the configured service and access
route respond with the expected data/interface using the available credentials.
Inspect response content and redirects as well as HTTP status: HTTP 200 may
contain a login page. Distinguish network/service failures, expired sessions,
missing required request identifiers, parser/schema failures and explicit
provider no-match results. Do not reject a requested lookup or report source
absence without checking the reason. When authentication is the blocker,
provide the provider's official login URL and explain which credential/session
needs renewal. A successful public metadata request does not validate a separate
authenticated sequence service. Recheck the intended route after renewal; do
not repeatedly send data requests with a session already known to be invalid.

## Cache misses require source lookup

For a requested protein-to-nucleotide mapping, nucleotide record or scaffold
length from a provider other than LOGAN, query compatible permanent caches first. If the requested information
is missing, continue directly to the source database using its documented
access method and available credentials; do not stop at "not cached" or ask
permission merely to perform that lookup. If a taxon/project identifier is
missing locally, attempt provider-side identifier/project discovery before
reporting it unresolved. Cache misses are not evidence of source absence.
Persist verified new relationships and retrieved records in the common provider
cache with source provenance. Report the actual source result or concrete
blocker (for example authentication, service failure or unresolved identifiers),
and distinguish methods attempted from those unavailable. Respect existing
bulk-download/file-count approvals. Do not substitute protein length times
three for an observed full nucleotide contig/scaffold length.


## Review storage before large operations

Before large downloads, extraction, indexing, sorting or exports, apply the
[shared storage review](references/batch-protocol.md#storage-review-before-large-operations):
check existing copies, estimate retained and peak temporary space, minimize
duplication, and monitor actual growth. Prefer compressed sources and streaming.
Do not duplicate metadata into an index when a key and source locator suffice.

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Before starting any operation that will create thousands of files, ask for the
user's explicit permission. This includes temporary fragments, cache objects,
logs and final outputs across all workers and stages, not only files per job.
Explain the estimated file count, total size, purpose, destination and retention,
and whether a design with fewer files is available. General approval to perform
a task does not authorize an undisclosed large file count. If file creation
unexpectedly grows into thousands, stop the affected producer and ask before
continuing; do not silently allow uncontrolled proliferation.

Standing exception authorized by the user on 2026-11-12: **“for diamond always allow.”**
DIAMOND jobs have standing approval for their temporary and result-file counts;
do not ask again solely because a DIAMOND job creates thousands of files.
Keep job inputs/settings explicit and retain completion/provenance records.
This exception does not authorize unrelated indexing or cache-file proliferation.

## Cache naming: check before creating directories

Cache paths must be shared by provider and data type, never named after a search
day, query, model or batch. Put request-specific artifacts in the configured
search output, not the persistent cache. Follow the [cache directory naming
rule](references/batch-protocol.md#cache-directory-names) before creating or moving a directory.

## Source-controlled workspace

Project repository: https://github.com/NLM-DIR/deepclust-retrieval (public).
Use the configured repository checkout (`REPOSITORY`).
Use the checkout's themed `scripts/deepclust/` directories for new edits and future jobs;
see `docs/code-layout.md` and `scripts/deepclust/layout.json` for current paths. Older
absolute `LOGAN.dir` script paths in dated notes describe the earlier deployment.
Workers already launched from that deployment may still be active; preserve
their source files until completion. Commit substantive procedure/code updates
to this repository, and keep installed source memos synchronized.

The canonical report's front sections document the complete query-to-contig/protein
workflow, all source-provider routes and cache locations. Diagram sources are
`figures/query_to_contig_pairs.dot` and `figures/provider_cache_scheme.dot`;
PNG images are embedded in the PDF and SVG copies permit detailed zooming.
Keep both diagrams and the cache inventory aligned with implemented procedures.
For a protein ID list, use the `scripts/deepclust/retrieval/retrieve_nucleotides.py` with
explicit --input, --output, --cache and --config. It dispatches configured providers
and exports consolidated nucleotide FASTA, ID relationships and unresolved reasons.
See docs/workflow.md and config/protein-id-retrieval.example.json. It does not
reconstruct AA sequences or original HSP fields from an ID-only input. Pair records
by explicit provider-aware identifiers and a many-to-many relationship table,
never by FASTA order. Preserve authoritative links, context type, original hit
columns, source/member AA, unresolved reasons and separate candidate evidence.

Use the installed [drostlab/deepclust_dataretrieval](https://github.com/drostlab/deepclust_dataretrieval) tools.

Use the canonical checkout above for code and VAST for scratch, outputs and large files. Earlier LOGAN.dir paths identify historical deployments. The software checkout is `${UPSTREAM_RETRIEVAL}`, pinned to commit `b406fec8460d8044697c057bcb8c34f63549d98e`. Its isolated `.venv` includes PyArrow and **DuckDB 1.5.6**. Do not upgrade this environment to DuckDB 2.0: upstream calls `con.sql(...).fetchone()`, which 2.0 removed. The main LOGAN environment may use a different DuckDB version.

## General documentation and local context

Use configured path roles in procedures; supply concrete paths explicitly when
executing. Resolve deployment locations from `Documentation_deployment_context`
and the relevant experiment record in the repository's consolidated evidence.
Keep scheduler/PID values, personal collection IDs, dated run paths and live
progress in receipts/evidence, not guides or PDFs. Preserve scientific accessions,
release identifiers, checksums and validated results. Check current receipts
before reporting status or resuming an experiment.

## Locate clusters using annotations

Installed launcher: `${TOOLS_BIN}/deepclust-find`. It puts the isolated DuckDB CLI on PATH for the upstream annotation-search script.

The annotation source is:

```text
${ANNOTATION_ROOT}/inputs/clust.dedup2.gretq5.eq_NR_id_for_centroid.with_NR_headers_and_UP_info.NR_or_UP_NOT_NA.Aug2025.txt.gz
```

Its complete-file analysis is under `${ANNOTATION_ROOT}/analysis/`. It has eight tab-separated columns: `cluster_rep`, `cluster_type`, `rep_altern`, `nr_id`, `nr_header`, `uniprot_id`, `uniprot_header`, `uniprot_keyword`; `NA` marks missing values.

The original **`cluster_rep`** identifies the cluster to retrieve. `rep_altern` is an NR-linked alternate representative, not the cluster lookup key. This annotation table contains no sequences, full member lists or pair identities. Size categories are 5–9 and >=10; exact sizes require the cluster index.

For a basic annotation search:

```bash
${TOOLS_BIN}/deepclust-find \
  -p '50S ribosomal protein L36' \
  -k nr_header \
  -o ${ANNOTATION_ROOT}/L36_search \
  -i ${ANNOTATION_ROOT}/inputs/clust.dedup2.gretq5.eq_NR_id_for_centroid.with_NR_headers_and_UP_info.NR_or_UP_NOT_NA.Aug2025.txt.gz
```

Choose a fresh output prefix: upstream overwrites `<prefix>.tsv` and `<prefix>.id.txt`. Allowed search keys are `cluster_rep`, `nr_id`, `nr_header`, `uniprot_id`, `uniprot_header`, and `uniprot_keyword`. Matching uses case-insensitive SQL `ILIKE`, so `%` and `_` are wildcards and accession searches are not inherently exact. The script interpolates SQL and does not reliably propagate SQL errors. For exact IDs or patterns containing apostrophes, use a parameterized Python DuckDB query instead; whitelist the column name and bind the search string. Check the actual TSV and ID output before treating a search as successful. Do not interpret a zero shell exit status alone as proof of a valid search.

## Retrieve full protein clusters

For persistent accession-to-cluster indexing, read
[the indexing and memory-recovery procedure](references/search/accession-index.md).
It covers file-count permission, cgroup-aware memory headroom, verified completion
and retries that preserve partitions and completed buckets.

Installed launcher: `${TOOLS_BIN}/deepclust-extract` (upstream `cluster_index.py`). Confirm the large database files exist before promising real sequence extraction:

- `joined_with_index_RowGroupFinal.parquet`: sequence IDs `f0`, amino-acid sequences `f1`, cluster IDs `f2`, global row numbers `f3`.
- `clust_index_RowGroup.parquet`: `RowStart`, `NMEMBER`, `CLUSTER`, `RowGroup`.
- Optional `SeqIdMapClustId.parquet`: maps member `SEQID` to `CLUSTERID`.

These large sequence/index databases are **not included in the software installation**. Check current VAST contents before acquiring them. The annotation file alone cannot supply sequences. Use the publisher's [data index](https://objectstore.hpccloud.mpcdf.mpg.de/deepclust/index.html) for current archives and sizes; do not initiate a multi-terabyte database download just to test installation.

Pass paths using the actual upstream spellings `-path_to_DCD`, `-path_to_index`, and `-path_to_output` (single leading hyphen). Use `--centroid_file` for one original cluster ID per line, or `--centroids` for a comma-separated list. Start with `--threads 1` and `--per-clust-output 1` to preserve native FASTA IDs. Linux multi-process extraction is supported; validate every worker's output because upstream does not propagate child failures reliably.

Create a fresh, empty output directory and pass it with a **trailing `/`**: upstream concatenates directory and filename strings. Per-cluster output writes `<cluster_rep>.fa`; combined output appends and prefixes IDs with an internal numeric value. Do not reuse a nonempty output directory. For large requests, set `--max_num_of_cluster_at_once` according to measured memory and requested sizes.

Upstream creates a DuckDB database named `persistent` beside the index Parquet file and reuses it without checking source identity. Keep index provenance with it; use a separate index directory for a different release, and do not blindly reuse an unrelated `persistent` database.

Verify that all requested IDs were found; each FASTA record count must match `NMEMBER`. Check sequence IDs and ungapped sequences, including clusters spanning multiple row groups. Record the software commit, dependency versions and source/index fingerprints. Original NR20 reports and NR10/NR15 reduced-hash clusters are separate datasets; do not relabel them as DeepClust results.

## Source nucleotide contigs and IMG/JGI project cache

For database-specific nucleotide retrieval, consult [the source skill/memo index](references/databases.md).
Each of the 14 sources has a separate `deepclust-<source>` skill and memo recording
verified procedures, persistent caches, failures and remaining implementation gaps.
Use the [batch retrieval contract](references/batch-protocol.md) for future BLAST runs.
Update the relevant source memo after new work; preserve dated evidence and both installed/repository copies.


For DeepClust hit-to-contig mapping, JGI metadata, file availability, restoration,
or cache reuse, read [JGI IMG reference](references/providers/jgi-img.md). It documents
the verified APIs, native project-ID parsing, authentication, size estimation,
and persistent cache at `${IMG_CACHE}/`.
Reuse cached project source files, retrieved full contigs and contig-location data.
The requested search is TBLASTN against full contigs; process supplied protein IDs only.
Preserve full BLAST rows in result mappings and retrieve complete nucleotide
contigs when requested. Protein-level SRC/MERC assemblies do not inherently
provide original nucleotide contigs; source-specific resolvers must report
missing mappings rather than inventing nucleotide sequences.

## Representative search database operations

For the NCBI shell-only representative-search tutorial, use the external example
configuration's `scheduler.project: unified`, `scheduler.queue: unified` and
`scheduler.parallel_environment: multicore`. Preserve user overrides; do not
embed these site defaults in launcher code. See the
[NCBI SGE defaults and discovery memo](references/batch-protocol.md#ncbi-sge-search-defaults-and-discovery)
for live option/access checks and the corresponding tutorial.

For all centroids, distinguish `deepclust_reps_blast.tar.zst.000` through `.005` from `deepclust_all_blast.tar.zst.*`, which contains the much larger all-member database. The representative FASTA is split into `centroids.dedup.faa.zst.00` through `.04`. These are split streams: concatenate in numeric order before zstd decompression; an individual part is not an independently compressed database.

Acquisition manifests and configured database roots:

- BLAST: `${REPRESENTATIVE_DB_ROOT}`. `reconstruction.json` must say `complete`; `database_prefix.txt` then gives the usable database prefix.
- FASTA: `${CENTROID_SOURCE_ROOT}`. `fasta_verification.json` records whole-stream MD5 and protein counts once complete. The five compressed source parts remain under `downloads/`; there is no permanent full uncompressed FASTA.

Use the download/reconstruction/verification scripts listed in `scripts/deepclust/README.md` for resumable acquisition. Check live states rather than assuming a prior job finished. When both formats are requested, stream-extract the BLAST archive with `--discard-archive-parts` to reclaim verified compressed intermediates as they are consumed. Preserve the FASTA compressed parts and all source/checksum manifests.

The installed `${TOOLS_BIN}/diamond-blast` is the official DIAMOND 2.2.8 binary with BLAST support. The older DIAMOND on the original PATH reports that it lacks BLAST support. DIAMOND 2.2.8 can query BLAST databases directly; no `.dmnd` conversion or legacy `prepdb` call is needed. Its metadata and direct BLAST self-search were validated on a small fixture. Record versions when running new searches.

The all-member master alias has 12 nested database aliases containing **896
physical volumes**. The shard runner resolves aliases recursively, rejects
cycles/duplicates/missing volume components, and checks summed volume metadata
against master NSEQ/LENGTH when present. Set `scheduler.max_parallel_jobs`
explicitly; the November 11 all-member run uses 100 concurrent tasks, eight
threads each, E-value 0.01 and the same XPO98011.1 query. `metadata_workers`
controls preparation only. Each shard uses the summed full-database residue count
for E-values. Do not substitute the 19.388-billion-row Parquet count for the
all-member BLAST master, which declares 22,788,145,167 sequence records.
A dependent merge validates every shard's completion receipt and output checksum
before publishing combined results; a finished SGE hold alone is insufficient.

New DIAMOND searches must always append `qlen`, `slen`, `qcovhsp` and `scovhsp`
to the standard twelve BLAST fields. The user explicitly requested retaining
all hits: do not add a coverage filter. The canonical shard runner enforces
these fields even for older submit configurations; frozen legacy manifests
retain their declared schema. `diamond.tsv` is headerless;
`diamond.with_headers.tsv` is labeled; `summary.json` contains native per-HSP
coverage statistics and exact-coordinate full-span counts. For expansion of
extended reports, explicitly pass `--hits-manifest /absolute/run/manifest.json`
to preserve every original field. Representative coverage is not member-specific
alignment coverage after expansion. Plot query-coverage distributions with
`plot_query_coverage_distribution.py` and explicit external configuration.

For representative-versus-full-search comparisons, distinguish accession overlap
from full-sequence equivalence. Identical score, E-value, coordinates and coverage
only select duplicate candidates; compare complete amino-acid strings before
excluding them. `compare_hit_sequence_duplicates.py` preserves all raw rows and
records exclusions separately, checks candidate sequences shared with the saved
Parquet expansion, and produces a collapsed comparison. Do not trim stops or use
a reduced amino-acid alphabet for exact sequence equality. The raw BLAST lacks
original-accession lookup support; use source-shard provenance and validated
title/sequence offsets. Unresolved lookup is not evidence of absence. See
`scripts/deepclust/README.md` and `config/hit-sequence-duplicates.example.json`.
The method only compares equal-statistic groups, not all sequences globally.

For a reproducible reliability evaluation, use `evaluate_representative_search.py`
with `config/representative-evaluation.example.json`. Reuse completed matched
searches, verify query/settings and expansion coverage, audit duplicates, and
retrieve the actual representatives of missed clusters. Compare seeded replay
with exhaustive DIAMOND `--swipe` at each original database's full search-space
size. A permissive diagnostic reporting threshold is not a new acceptance cutoff.
Preserve all alignments and distinguish representative score failure, seeded
versus exhaustive differences, and unresolved database membership. Report both
directions of the search-set difference, confidence-stratified recovery and
original runtime costs. Do not call expansion-only members validated query hits,
or generalize a single-query audit to every protein family. See the procedure in
`scripts/deepclust/README.md` for inputs, completion checks and current limits.

For effective representative-search results, score every expanded member
against the query before accepting it. Use `refine_expanded_hits.py` through the
evaluator with `refine_members: true`; retain the full-search E-value cutoff and
full database residue count. Compare literal complete sequences in both
directions, preserving all accession aliases and full hit rows. Missing output
has no recorded E-value. Extra subset-search hits may be full-search heuristic
misses; verify original database presence and sequence identity before calling
them false positives. The representative-cutoff PNG must count representatives
only when requested, with measured seeded recovery distinguished from exhaustive
score projections. Do not generalize subset diagnostics to whole-database costs.


When a selected-protein search reports hits missing from the full search, replay
the original physical source shards before blaming E-value scaling or the merge.
DIAMOND 2.2.8 keeps adaptive ranking active with `--max-target-seqs 0`; unlimited
reporting does not mean every seeded target reaches gapped extension. Compare an
unchanged replay with `--no-ranking` and a separate `--gapped-filter-evalue 0`
control. Preserve the full statistical database size and every other parameter.
Use `replay_search_context.py` and `summarize_search_context.py`; compare all
original alignment fields, not just accession recovery. See the consolidated
evidence/report for measured scope. Do not silently alter production defaults
or claim ranking-disabled searches are exhaustive.
User instruction on 2026-11-12: **DO NOT PATCH search results.** When search
settings change, produce a fresh complete run across all shards with identical
settings. Merge only that run's validated outputs; diagnostic replays stay
separate evidence. The mixed-result patching script was deleted. The canonical
`scripts/deepclust/search/search_diamond_shards.py` requires explicit `search_settings.no_ranking` and
its uniform-run merger rejects foreign or differently configured receipts.

For many HMM profiles, distinguish database versions: PyHMMER `SequenceFile(format="ncbi")` supports direct BLAST access through Easel, whose checked reader supports v4 only. The first physical DeepClust all-member volume checked on November 12 has v5 format. For v5, use a compatible sequence reader or stream `blastdbcmd` output; do not assume native Easel compatibility. A possible approach is PyHMMER `hmmsearch`: read bounded sequence batches once, share each digital sequence block across model-search threads, and preserve the original IDs. Benchmark with the actual HMMs before selecting batch sizes or claiming a runtime. Use a consistent full-database search size for sequence E-values across batches, and handle domain search-space statistics when merging results. Multiple models in command-line `hmmsearch` cannot share a single non-rewindable target stdin stream; use batches or a seekable temporary FASTA if using that CLI.

Use explicit job paths/accessions. Generic defaults and pinned source settings remain in `scripts/deepclust/runtime_defaults.json` and `scripts/deepclust/source_releases.json`; inspect --help and the memo's explicit-configuration update before reusing older commands.

For the representative HMM search and requested length count, read
[the length-filter procedure](references/search/hmm-length-filter.md). The current
rule permits X and excludes only length >100,000; X counting/listing is cancelled.

For multiple HMMs, such as the recombinase library, read
[the library-scan procedure](references/search/hmm-library-scans.md). It distinguishes
hmmscan statistics, streaming, model cutoffs and the separate scan projects.

## Mapping-only requests

When only scaffold/nucleotide accessions and full lengths are requested, use
`scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only` with explicit input, output, common
metadata-cache and provider-config paths. This mode does not download nucleotide
sequences. Its adapters currently cover IMG/M, NR, GTDB-derived AGNOSTOS IDs and
MGnify; other providers are explicitly reported as unsupported in this mode.
Do not substitute the full-sequence path or a CDS span for a missing full length.
Read the mapping-only section of the repository's `docs/workflow.md` for cache,
resume, occurrence scope and the optional existing-local-MGnify-metadata scan.

## Keep test descriptions and PDF current

When adding or changing tests, update the validation document and rebuild its PDF
in the same change; follow the [test documentation rule](references/batch-protocol.md#test-documentation-and-pdf-updates).
