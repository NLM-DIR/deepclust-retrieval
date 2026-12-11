<!-- Helper paths are indexed in ../../docs/code-layout.md. -->
# DeepClust data inspection

## HMM worker runtime

The user-approved default for long HMM workers is seven days
(`h_rt=168:00:00`), supplied through `scheduler.worker_resources` in external
configuration. All three HMM example configurations use this value. It applies
to new submissions and retries, subject to queue acceptance; it does not change
the limit of an existing job. Preserve original run manifests and receipts.
Completed shards can be reused. The original worker restarts interrupted shards
from the beginning; `scripts/deepclust/hmm/resume_hmmscan.py` adds accession-based continuation for
stopped physical-BLAST hmmscan shards. Merge jobs retain their separate short
resource request.

For small pressed libraries, the measured optimized configuration uses
`hmm_threads: 0`, three worker slots, and
`model_storage: {"mode": "node_local", "scratch_env": "TMPDIR"}`. The scratch
variable must exist on the worker. Only the model text and four pressed indexes
are copied, with SHA-256 verification before and after transfer. Temporary models
are cleaned up on normal or handled-exception exit; protein FASTA is still streamed.
The estimate includes temporary copies and refuses thousands of files unless
`file_count_explicitly_approved` records actual user approval.

`benchmark_hmmscan.py --config /absolute/config.json` compares explicit thread
counts and model placements on identical in-memory samples and consensus
controls. It requires exact agreement of normalized sequence/domain records.
`tests/run_hmm_serial_smoke.py --config /absolute/config.json` is an opt-in farm
integration fixture for the complete extraction/filter/search/merge path.
Benchmark configuration and results are retained with the experiment; consolidated
statistics are in `Recombinase_HMM_optimization`. Small-sample speedup does not
guarantee whole-database timing.

`prepare_hmm_accession_suffix.py --config CONFIG` prepares an independent
physical-volume suffix experiment. Supply the normal hmmscan configuration plus
`source_run`, `source_task`, and `start_accession`; `database` must be that exact
physical volume and `output` must be new. It verifies the accession, source
fingerprints and model/HMMER identity, then freezes a small BLAST alias and streams
from that accession inclusively. Submit with the canonical shard runner. This
does not stop or modify the original job and does not add the new results to it.

`compare_hmm_run_progress.py --config CONFIG` samples configured `runs` (each
with `label`, `run`, `task`) into one `history` JSONL and one `output` JSON. Set
`samples` and `interval_seconds` explicitly. Optional `evidence`/`evidence_key`
publish the comparison in the consolidated evidence. Zero last-hit advancement
means the hit-based rate is unavailable, not that the process did no work.
For a controlled speed comparison, use `benchmark_hmmscan.py` on the suffix alias
so both configurations receive the same input, and verify exact result agreement.

`sample_hmm_input.py --table TABLE --strace STRACE --seconds SECONDS --scratch DIR`
is an optional brief node-side diagnostic when hits are too sparse. It finds the
unique HMMER process writing that table, observes stdin-read headers, signals
only its own tracer to detach, and checks that HMMER remains present and detached.
Resolve sampled accessions to source OIDs to estimate input throughput between
probes. Small stdin read-ahead and tracing overhead remain; this is not an exact
completed-query counter. Do not infer a stalled scan from an empty hit buffer.

The `scripts/deepclust/hmm/resume_hmmscan.py inspect --run RUN --task TASK` locates a
safe common accession boundary in the raw hit/domain tables. Use `resume
--config CONFIG --task TASK` only for a stopped shard. Original partial tables
are preserved; repaired prefixes and new suffix outputs are separate. A verified
BLAST alias starts at the accession without dumping earlier sequences. The same
HMMER parameters are retained and the checkpoint protein is searched again.
`recover-timeouts --config CONFIG`, scheduled after the source array, submits
only accounting-confirmed runtime-limit exits and creates a new dependent merge;
the old merge remains user-held because the farm rejects `qalter -hold_jid`.
See `config/hmm-checkpoint-resume.example.json` and the HMM-library memo for
limits, file-count protection and the opt-in farm integration fixture.

## Per-model HMM score distributions

For requested status updates, run `report_hmm_progress.py --config CONFIG`
using `config/hmm-progress.example.json`. It reports all shard positions and
current hit/job counts, plus changes since the last invocation. One latest JSON
and one JSONL history are maintained outside the repository. Optional publication
updates the existing consolidated evidence file. It handles accession-checkpoint
continuations without counting their boundary twice. Position changes are
lower-bound observations, not exact processed-sequence counters; no new hit is
not evidence of a stopped process. This command never changes farm jobs.

`plot_hmm_model_scores.py --config /absolute/config.json` produces one PNG with
one histogram per HMM, using full-sequence bit scores and marking each model's
sequence GA cutoff. It supports raw `hmmscan` tables (`input_format: hmmscan`)
and the validated normalized merged table (`input_format: merged`). Live reads
are bounded at each file's initial byte length; incomplete trailing lines are
excluded. These snapshots are explicitly partial, not a completed search.

Use [the configuration example](../../config/hmm-score-plot.example.json).
For partial input, set `input` to the raw table glob (or a list of globs) and provide
`expected_input_files`. Include both `shard_*.hits.partial` and
`shard_*.hits.hmmscan.tbl` while shards are finishing. The completed raw table
takes precedence for the same shard; normalized `.hits.tbl` files must not be
included in this raw-input mode. For final input, supply the merged `hits.tsv` and its
`summary.json`; their checksum and row count must agree. `--wait` waits for that
completion receipt before plotting. Rebuild the same PNG when the scan finishes.
Bin counts, model metadata, source fingerprints, configuration and PNG checksum
are saved under the selected key in the consolidated evidence file. Axis ranges
are independent and linear. Set `panel_order: hits_desc` for decreasing hit count
(ties by model name), or `model` for alphabetical order. The figure includes reported hits only; a protein
may contribute a row to several models. No new score or E-value filter is applied.

An optional `database_output` creates a second PNG comparing unique protein IDs
and protein–model hit rows by retained source label, sorted by unique-ID count.
Supply `database_title` and `database_labels` (display aliases) explicitly. Source
classification matches `count_deepclust_sources.py`: IMG/JGI and NovelFams labels
are grouped; MGV-GENOME is recognized; other prefixes remain visible. IMG/VR
membership cannot be inferred separately from these labels. These are counts of
representatives with reported hits, not cluster-expanded counts or unique amino-acid
sequences. Both charts and their statistics use the same bounded input snapshot.

## Current launch routes

`launch_nucleotide_jobs.py` uses `retrieve_img_batch.py --config` for IMG and
`nr_internal_id.py --update-run` for NR. Supply `--img-config` and `--nr-config`
when those inputs are present; `--project-cache` alone no longer selects the
older IMG path. Use `--dry-run` to inspect all commands before launch. See
[the workflow](../../docs/workflow.md#retrieve-complete-source-contigs) and
[`nr-internal-route.example.json`](../../config/nr-internal-route.example.json).
The portable NR wrapper remains available for environments without internal access.
The prepared batch launcher uses `providers/ncbi/nr_internal_id.py`.
IMG jobs use `providers/img/retrieve_img_batch.py`; the superseded generic JGI
wrapper has been removed. See [the directory map](../../docs/code-layout.md).

The standalone `LOGAN.search_representatives.py` reports the standard twelve
fields plus `qlen`, `slen`, `qcovhsp`, and `scovhsp`, retains partial-coverage
hits, and validates the actual configured E-value cutoff. Adaptive ranking is
disabled by the external default; `--ranking`/`--no-ranking` explicitly select
and record the behavior. The canonical farm runner remains
`scripts/deepclust/search/search_diamond_shards.py`; this standalone entry point does not modify it.

## Score every member of one cluster

`plot_cluster_member_scores.py --config /absolute/config.json` retrieves the
complete cluster through the persistent index and sequence Parquet, checks the
member count and unique accessions, then runs DIAMOND `--swipe --no-ranking`
against the supplied query. Use the external
[`cluster-member-scores.example.json`](../../config/cluster-member-scores.example.json).
The query checksum and statistical database size must match the supplied full
search manifest. Original sequences are preserved. The diagnostic reporting
threshold permits weak alignments; the acceptance threshold only colors the plot.
Each protein contributes its highest-bit-score HSP (lowest E-value breaks ties).
Unreported members are listed separately and never assigned invented scores.
Raw HSPs, best-hit TSV, combined FASTA, configuration, source fingerprints and
completion receipts stay in the configured output directory. The PNG shows
log10 E-values and bit scores, with configurable histogram bins and count scale.
Purple vertical lines and legend labels mark the representative’s own best-HSP
E-value and bit score; an unreported representative is explicitly labeled.

Dependencies are DuckDB/PyArrow for extraction and Matplotlib/NumPy for plotting.
If these are installed in separate environments, run `--align-only` with the
data environment, followed by `--plot-only` with the plotting environment and
the same configuration. Plotting verifies the saved alignment checksum.
This diagnostic does not modify any production search results.

`rescore_sequence_subset.py --config /absolute/config.json` separately verifies
selected exact sequence hashes against the source cache, rescoring one accession
per hash with the full statistical database size and comparing all original hit
fields. Its explicit configuration and receipt are preserved with each run.

## Stream HMM-hit cluster members directly into HMMER

Use `LOGAN.expand_diamond_hit_clusters.py --hits-format hmmer` with labeled
`hits.tsv` from `scripts/deepclust/search/search_hmm_shards.py`. The `target` column is the cluster key.
For unmodified `hmmsearch --tblout` output, including concatenated tables from
several shards, use `--hits-format hmmsearch`. This reads the protein identifier
from the target column, ignores HMMER comments, retains the original model and
score fields, and rejects an incomplete final row. The plan and each stream are
checked against the input hash and the Parquet/index fingerprints.
Requested cluster IDs are registered with DuckDB in one Arrow batch; this avoids
individual inserts when a search returns many representatives. The HMMER input
checksum is calculated incrementally instead of loading the full table into RAM.
Pass sequence Parquet, cluster index, output prefix, threads and memory limit
explicitly. First use `--prepare-plan-tasks N` to write a shared JSON plan. This
reads cluster-index metadata and Parquet rowgroup bounds, not protein sequences.
It partitions sorted cluster IDs into disjoint tasks, keeping each cluster whole.
Unindexed IDs are checked by exact `f2` matches during streaming; absence from the
cluster index alone is not interpreted as absence from the sequence Parquet.

Use `scripts/deepclust/search/search_hmm_shards.py prepare-parquet --config /absolute/config.json`, then
its `submit` mode. See `config/hmm-parquet-stream.example.json`. Explicit
`search_space_sequences` sets the common HMMER `-Z`; do not use each task's count
as a replacement for the chosen statistical search space. The frozen run includes
the extraction code, shared plan, representative hits and their completed receipt.
Each farm worker calls the expander with `--plan-file`, `--plan-task` and
`--stream-fasta`, piping full sequences through the length filter into HMMER.
No FASTA or member-sequence TSV is written during this streaming route. Preserve
X; exclude only the explicitly configured length limit. Whole-cluster member
counts and rowgroup membership are validated before successful completion.

For a multi-model raw `hmmsearch` follow-up, set `representative_hits_format` to
`hmmsearch`, `hmmsearch_multimodel` to `true`, `model_storage.mode` to `shared`,
and provide `hmmsearch_settings` with explicit positive `E`, `domE`, `Z`, and
`domZ`. A verified concatenation receipt is accepted when it records the input
table's matching SHA-256. Each task re-streams its identical Parquet partition
once per model, retaining one consolidated hit table and one domain table.
The extractor receipt's cluster sizes and filter QC counts are compared across
every pass; differing counts fail the task. This does not independently hash
the members of each repeated stream. This approach preserves
`hmmsearch` statistics but reads the selected Parquet data once per model and
can be expensive. It does not save a member FASTA; use the extractor's explicit
`--fasta-output` only when a retained FASTA and its storage are authorized.

The final merge checks that every requested cluster was processed exactly once,
that indexed member counts agree, and that extractor/filter/HMMER counts reconcile.
HMM member scores are calculated independently of representative scores. Raw
HMMER outputs, labeled hit/domain tables, compressed length exclusions, logs and
completion receipts are retained until the user requests cleanup. For an authorized
post-merge cleanup, run `scripts/deepclust/hmm/cleanup_hmm_run.py --run RUN` after
the merge. It verifies the final output checksums and each shard receipt, writes
and verifies consolidated compressed raw hit and domain archives, then deletes
the corresponding per-shard tables and recognized run-owned temporary files.
Final labeled tables, raw archives, configuration, logs, exclusions and receipts
remain. The cleanup receipt records source hashes and offsets. A missing or
failed merge prevents deletion. A failure at any pipeline stage prevents a
successful result. The November 13 request uses 50 parallel tasks and fewer than
1,000 files across the run, including logs and receipts.

The expander also supports consolidated TSV export, preserving all original hit
fields plus `cluster_id`, `member_id` and `member_sequence`. Optional
`--fasta-output` exports full-member FASTA when explicitly requested; `.gz`
suffixes enable compression. These export modes are not used by the farm stream.

## Evaluate representative search plus expansion

For the shared representative-to-member search and source-DNA retrieval steps across DeepClust, MGnify, LOGAN and ClusteredNR/NR, see [Finding proteins and their source DNA through representative clusters](../../docs/representative-search-comparison.md).

Use `evaluate_representative_search.py --config /absolute/evaluation.json` with
[the external configuration template](../../config/representative-evaluation.example.json).
This is a single-query audit against a completed full-search reference. It reuses
searches; it does not silently launch another multi-terabyte search or build a
new accession index. The scientific question is how many direct hits are retained
by representative selection and expansion, and why the remaining hits are missed.

1. Use `scripts/deepclust/search/search_diamond_shards.py` for a representative and all-member search of
   the same query, engine version, sensitivity and reporting settings. Preserve
   all sixteen mandatory hit fields and completion receipts. The original runs
   use each database's full residue count for E-values, not a shard's size.
2. Expand the selected clusters using `LOGAN.expand_diamond_hit_clusters.py`,
   preserving member accessions and full amino-acid sequences. Supply the labeled
   representative/full hit tables, manifests, expansion and timing receipts.
3. The evaluator checks query fingerprints, engine/settings agreement, exact
   expansion coverage, original hit rows and any reused mapping/duplicate
   receipts. Set `mapping_summary` and `duplicate_summary` to verified existing
   receipts, or leave them null to run the existing index lookup and sequence
   duplicate comparison automatically. A completed accession index is required
   when mapping must be calculated.
4. Report raw accession overlap and the corrected comparison after collapsing
   full-sequence-confirmed duplicate candidates. Track Parquet accession absence
   separately from unselected clusters. Preserve source aliases and raw hits.
5. Retrieve every missed cluster's actual representative from the installed
   representative BLAST database. Check exact titles and decode complete
   sequences. A failed ordered-title lookup remains unresolved, not evidence
   that a representative is absent. Retrieve all representatives into one FASTA,
   never one file per cluster.
6. Run DIAMOND four ways: original seeded cutoff; permissive seeded diagnostic;
   exhaustive `--swipe` at the original representative search-space size; and
   exhaustive alignment at the full-search size. The latter two bypass seed
   selection. Both use a permissive diagnostic reporting threshold, retaining
   raw/bit scores, E-values, coverage and gapped alignment strings. Classify using
   the original cutoff, never the permissive diagnostic threshold. Match
   `seed_algorithm` to the original logs (1 is query-indexed for this example).
7. Export every missed cluster's representative and strongest member scores,
   counts of missed members, cutoff failures and seeded/exhaustive discrepancies.
   Summarize recovery as the direct-hit confidence threshold tightens while
   keeping the original representative expansion fixed. Include expansion yield
   and original runtimes; these are not biological precision/recall or intrinsic
   speed guarantees.
8. With `refine_members: true`, `refine_expanded_hits.py` searches the query
   against **every expanded member**, using the full-search cutoff and full
   database residue count. An inherited representative E-value is never treated
   as a member score. All original full-search protein sequences are retrieved
   into one cache, and literal full-sequence sets are compared in both directions.
   `full_only_sequences.tsv` and `filtered_only_sequences.tsv` contain one row
   per sequence with all accession aliases; corresponding hit tables preserve
   the original alignment columns. The evaluator also verifies whether each
   filtered-only protein exists unchanged in the original full BLAST database.
9. `representative_cutoffs` evaluates modest representative thresholds while
   leaving the full reference fixed. `confidence_cutoffs` instead stratifies the
   full-reference hit confidence while keeping expansion fixed; do not confuse
   these two analyses. The relaxation projection uses measured permissive and
   exhaustive representative scores to estimate what a larger representative
   E-value would admit. It launches no relaxed whole-database search and does
   not promise seeded recovery from an exhaustive score.

The main outputs are `complete.json`, `missed_cluster_diagnostics.tsv`,
`coverage_by_direct_hit_confidence.tsv` and four labeled diagnostic alignment
tables. There are a few dozen files, independent of the number of clusters.
Full-sequence caches, source references, configurations and checksums are retained.
A repeated command validates a completed audit's inputs, helper code, dependency
receipts and output checksums. `--rerun` explicitly repeats the small diagnostic
and preserves the previous completion receipt; original full searches stay intact.

The current implementation requires a nonempty full-search reference and one
direct row per subject; multiple queries or multiple direct HSPs per subject are
rejected pending an explicit aggregation policy. The initial duplicate audit is
limited to equal-statistic candidates; member refinement compares every full-hit
sequence with every expanded sequence. A successful result for one query cannot establish
reliability across unrelated protein families: run the same procedure separately
for additional user-selected queries and retain per-query results.

`diagnose_filtered_only_hits.py --config /absolute/diagnostic.json` separately
reruns filtered-only proteins retrieved from the original full BLAST database.
Supply `output`, `query`, `direct_manifest`, `direct_hits`, `filtered_only_hits`,
`expansion`, `source_presence`, `diamond`, `member_filter_diamond`, `makeblastdb`,
`threads`, `seed_algorithm` and `diagnostic_evalue`. It compares seeded and
exhaustive results with the original member-filter rows, verifies all requested
proteins are returned exhaustively, and records both executable checksums.
Missing output from the original search has no recorded E-value; never replace
it with an invented E-value above the cutoff. A permissive diagnostic E-value
such as 1e100 removes effective significance filtering but is not an acceptance
threshold for production results.

`plot_representative_cutoff_recovery.py --config /absolute/plot.json` measures
seeded recovery on the missed-representative subset at each configured cutoff.
Its graph counts representatives only, never weights by cluster-member proteins.
The second curve projects the existing exhaustive scores. Supply `output`,
`diagnostic_completion`, `cluster_diagnostics`, `cutoffs`, `zoom_max`,
`annotate_cutoffs`, `dpi` and `png`. Probe alignments and logs are combined into
two files; `--reuse-probes` validates their fingerprints and redraws without new
searches. Counts on this diagnostic subset do not forecast whole-database output
size or guarantee identical heuristic behavior in a full representative search.

## Sequence-confirmed duplicate hits

`compare_hit_sequence_duplicates.py --config /absolute/job.json` groups direct
hits with identical values in every reported column except subject accession,
then retrieves and compares full amino-acid sequences from their original BLAST
volumes. Equal alignment statistics alone never justify exclusion. Stops and
other residue symbols are preserved without normalization. Candidate accessions
shared with the representative expansion must also match its saved full sequence.

Use [the external configuration example](../../config/hit-sequence-duplicates.example.json).
The original hit files stay intact. The output directory contains a single
sequence cache, a candidate audit preserving all hit columns, a collapsed hit
table, remaining direct-only rows, and one completion summary. To resume a
verified partial sequence cache, explicitly supply its current SHA-256 as
`reuse_sequence_cache_sha256` in the configuration. It requires one direct hit
row per subject; multiple-HSP inputs are rejected instead of silently reduced.

The raw database lacks an accession lookup index. Retrieval uses source shard
provenance, exact title lookup and BLAST sequence offsets. Binary search is only
an optimization for ordered titles: a failed lookup remains unresolved. The
decoder is tested against original FASTA and the official BLAST reader, including
internal/terminal stops. Full source lengths must agree with DIAMOND `slen`.
No complete-dataset deduplication or global sequence sensitivity is claimed:
only identical-statistic groups are sequence-compared. Within confirmed groups,
retain a member already in the expansion when possible, then use accession
lexicographic order to break ties. Preserve the full alias audit for source
contig retrieval.

## IMG batch protein-to-scaffold mapping

For a retrieval audit restricted to proteins found by both search routes, run
`audit_shared_hit_retrieval.py --config /absolute/job.json`. Supply the filtered
member hit table/completion receipt, fresh full-search table/manifest/summary,
provider state root, completed IMG and exact IMG/VR exports, record-kind classes,
cutoff, compressed per-protein audit path, and consolidated evidence path/key.
The script verifies the search query, statistical size and output fingerprints,
joins exact accessions, excludes read-only recoveries from full-record totals and
keeps IMG/VR as a non-additive subset. The current configuration and results are
under `Shared_search_hit_retrieval_20261112` in `data/project-evidence.json`.

`analyze_shared_retrieval_gaps.py --config /absolute/job.json` investigates the
remaining MGnify, IMG and AGNOSTOS gaps within that audit. It checks historical
MGYP headers against existing contig indexes, optionally reads full cached DNA,
classifies IMG legacy identifiers, and intersects HMP assembly/candidate manifests.
It writes two audit artifacts and does not change production states or translate
proteins. Pass all source paths and the allowed historical-ID delimiter explicitly.
Results and the live-probe receipts are recorded under
`Shared_search_first_three_gap_analysis_20261112`; recovered candidates remain
separate from production retrieval counts until integrated.

`map_img_requested_proteins.py --config /absolute/job.json` is the primary
known-taxon mapper. When explicitly configured, it first resolves exact IDs
against the local IMG metadata export; unresolved records use Expanded Gene
List HTML → paginated JSON. The documented HTTP configuration uses 50 proteins
per batch and three concurrent batches. The mapper reuses
the permanent relationship cache, skips and reports unmappable proteins, and resumes
with `--resume`. It modifies neither cart and does not download DNA. See the
[current procedure](../../docs/img-scaffold-retrieval.md) and
[complete external configuration](../../config/img-batch-mapping.example.json).
The [local export guide](../../docs/img-local-metadata.md) describes coverage,
null lengths and the remaining remote nucleotide retrieval step.

Project acquisition now stops at verified source files. Bundle extraction and
ranked/restoration workers do not initiate gene indexing. The retained
`repair_img_project_indexes.py` command retrieves only supplied IDs through
`retrieve_img_requested_contigs.py`. The IMG/VR parent worker uses known original
scaffold IDs and verifies their taxa. See the guide's **Cached project sources and
requested-record extraction** section for manifests, output fields and resume.
The shared cache reader is `img_cached_sequences.py`; the current batch driver
does not import the older online workflow.

## Full-database inspection

`hash_all_deepclust.py --config /path/to/job.json` hashes **every physical row**
of the full sequence Parquet, using the A20 and BLAST A10 encodings in one read.
Start with [the explicit job configuration](../../config/all-protein-hashes.example.json).
It reads amino-acid buffers directly into a native helper, writes resumable
32-byte digest chunks, and preserves original row order within each chunk.
Chunk receipts give source row offsets, row-group ranges, counts and checksums;
an accession is recovered from that physical row in the immutable input Parquet.
Duplicate proteins are hashed too. No centroid selection precedes hashing.

After hashing, GNU sort with zstd-compressed spill produces
`deepclust.all.A20.sha256.sorted.gz` and
`deepclust.all.A10.sha256.sorted.gz`. Both contain unique lowercase hex hashes,
one per line, sorted with `LC_ALL=C`. Receipts distinguish input protein rows
from unique hashes. Row-level mapping requires retained binary chunks; this project pruned those intermediates after verification and preserves their receipts.
Allow 64 bytes per input row for the binary pair (1.24 TB for 19.388 billion
rows), plus compressed final files and external-sort scratch. Alphabets sort
sequentially to bound scratch and memory use.

If cancelling a queued comparison requires retiring the controller, an existing
comparison worker can continue independently under `finish_hash_comparison.py`.
Pass the output directory, alphabet, worker PID, Linux process start ticks and
heartbeat interval explicitly. It checks the exact worker command and validates
the final query checksum, unique/set counts and reference fingerprint before
publishing completion. This avoids restarting a long active comparison. Completed
raw hash chunks can be pruned after retaining their receipts and verified sorted
output; do not relaunch the full hash driver against a pruned chunk directory.

To retain only reference hashes absent from DeepClust, run
`export_reference_only_hashes.py --config /path/to/job.json` using the
[explicit export configuration](../../config/reference-only-export.example.json).
It streams sorted DeepClust hashes against the existing sorted binary reference,
exports only reference-minus-DeepClust, and counts both missing and shared hashes.
There is no protein rehashing or additional sorting. Outputs are
`reference_only.sha256.sorted.gz` and `counts.json`; the latter includes the
reference label, common/reference-only counts, source identities and exported
line count/checksum. Outputs stay partial until every pipeline stage succeeds,
the complete query checksum matches its sorting receipt, and all set counts agree.
The decoder is an explicit command array; parallel gzip decoding can use the
optional pinned dependency in `requirements-hash-export.txt`. A plain decoder
such as `gzip -dc {input}` also works. This export needs a fresh pass over the
sorted query if an earlier counts-only run did not retain missing hashes.
The original counts-only native-helper invocation remains compatible.

`nr_category_compare.py --config /path/to/job.json` compares the exported
IPG20-minus-DeepClust input hashes with a separately pinned NR BLAST snapshot.
Use [the explicit NR configuration](../../config/nr-category-scan.example.json).
It indexes the existing input hashes and streams each NR volume twice: once for
OID/sequence, once for all OID/accession/taxid/leaf-taxid deflines. A sequence is
hashed once even if it has many deflines. Scientific classification follows the
pinned NCBI taxonomy, including merged taxids, rather than organism-name guesses.

The requested groups are Animals (Metazoa), Plants (the union of Viridiplantae,
Rhodophyta and Glaucocystophyceae, covering Archaeplastida), Fungi, Protists
(remaining classified Eukaryota), Bacteria, Archaea and Viruses. Broad ambiguous
ancestral taxa and unresolved generic eukaryotes remain Unclassified. The last
group is an audit outcome, not a forced placement among the requested groups.
Leaf-taxid evidence takes precedence over a broad primary taxid where available.

Input matches produce counts only. Shared atomic bit masks count a matched input
hash once per applicable class, even across several deflines, OIDs or volumes;
counts across classes may overlap. NR hashes outside the input produce one
representative per hash/class, chosen deterministically from the reported defline
accessions. These outside-input NR records may already occur in DeepClust: the
input itself contains only IPG20 hashes absent from DeepClust.

Completed volume receipts permit restart. Source file fingerprints and taxonomy
rules are pinned; changing classification requires fresh scan masks and volume
outputs, while the input hash index and unchanged NR snapshot can be reused.
Final output can be compressed TSV with `sha256`, `category`, `protein_accession`
and `taxid` columns. The Parquet grouping intermediate is removed after verified
TSV conversion. No complete extracted NR FASTA is retained.

All repository statistics remain in `data/project-evidence.json`. The optional
`publish_nr_statistics.py --config /path/to/job.json` waits for a validated final
summary, merges it into that file and commits/pushes only that tracked file.
It checks the configured branch and refuses publication if unrelated staged
changes exist. Large representative tables and live progress remain outside Git;
no separate per-run reports are added to the repository.

Optional `compare_references` streams the final sets against existing binary
reference indexes; it never hashes NR or IPG. Use an empty object to skip
comparisons. A20/IPG20 and A10/NR10 are separate reference sets; result counts
refer to distinct whole-sequence hashes, not accession rows or homology.
Source/index fingerprints and alphabet provenance are pinned. Resume with the
same configuration under nohup; completed chunks and sorted files are reused.
Monitor `status.json`, `sort_status.json`, comparison progress and the launcher
log. A hash-stage completion alone does not mean sorting/comparison finished.

All job-specific inputs, run/protein IDs, cache/output paths, token-file paths and
machine-specific executable paths must be passed explicitly. Scripts no longer
select a saved experiment by default. Generic tunable defaults are in
[runtime_defaults.json](runtime_defaults.json); provider release URLs, checksums,
sizes and record counts are in [source_releases.json](source_releases.json).
Use `--defaults-file FILE` / `--sources-file FILE` for external overrides and normal
CLI flags for individual settings. Missing required job inputs fail before work.

All 44 original Python tools/modules were audited; `script_config.py` supplies the
shared configuration loader. See `configuration_audit.json` for changes.
Run parameters and complete commands are saved with the run in
`${SEARCH_OUTPUT}/nucleotide_by_db/execution_parameters.json`.
Older case notes are historical; consult `--help` for newly required arguments.

The one-protein LOGAN driver is `merc_logan_tblastn.py`; pass `--proteins-tsv`,
`--protein-id`, `--cache` and `--output`. It downloads at most the selected run,
streams decompression into makeblastdb, validates the DB, deletes its owned
compressed temporary input, and retains no full decompressed FASTA. Repeat queries
reuse the shared DB without a network request and extract full hits with blastdbcmd.
Results record alignment identity/coverage and per-stage wall timings; similar
candidates are distinguished from full-length exact protein matches.


[agnostos_metadata.py](providers/agnostos/agnostos_metadata.py) caches and checksum-verifies the
published AGNOSTOS gene/contig/sample tables, filters requested proteins and
preserves all original hit columns in mapping exports.
[agnostos_source_contigs.py](providers/agnostos/agnostos_source_contigs.py) consumes those mappings,
retrieves and caches original Tara assembly tables, NCBI genomic FASTAs, GTDB UBA
genomes and GOS reads, and saves complete nucleotide records. Unsupported original
source URLs and mismatched/reassembled contig IDs remain explicit unresolved
records. Persistent cache: `${AGNOSTOS_CACHE}/`.

[mgnify_bulk_mapping.py](providers/mgnify/mgnify_bulk_mapping.py) downloads the MGnify 2026_07
occurrence metadata with resumable parallel HTTP ranges, indexes requested MGYP
proteins, preserves full hit rows in occurrence exports, and can hand off to
full-contig retrieval. Persistent metadata and assemblies live under
`${MGNIFY_CACHE}/`. See
[workflow](../../docs/workflow.md) and [MGnify procedure](../../skills/deepclust-mgnify/references/memo.md) for launch, cache and status details.

[LOGAN.inspect_deepclust.py](acquisition/LOGAN.inspect_deepclust.py) validates a downloaded gzip/HTTP checksum, reads its complete eight-column TSV strictly, and reports exact identifier counts, annotation coverage, representative source prefixes, examples and annotation summaries. Its temporary DuckDB database and spill files are removed after analysis; the compressed source and small reports remain on VAST.

Run from the repository root using the isolated Python environment. Supply `--output-dir`, `--scratch-dir`, and optionally `--http-headers`; existing summaries are never overwritten.

The upstream retrieval tool is installed at `${UPSTREAM_RETRIEVAL}`, with launchers `${TOOLS_BIN}/deepclust-find` and `${TOOLS_BIN}/deepclust-extract`. Use the [retrieval skill](../../skills/deepclust-retrieval/SKILL.md) for validated command syntax, required Parquet inputs and output checks. DuckDB 1.5.6 is pinned in the tool environment because upstream uses an API removed in 2.0.

## Representative databases

- [LOGAN.download_centroids.py](acquisition/LOGAN.download_centroids.py): Resume and verify all five published centroid FASTA zstd parts against the publisher's MD5 list.
- [LOGAN.verify_centroid_fasta.py](acquisition/LOGAN.verify_centroid_fasta.py): Stream the five parts through decompression, check the complete original FASTA MD5, and count proteins without retaining an uncompressed copy.
- [LOGAN.download_blast_representatives.py](acquisition/LOGAN.download_blast_representatives.py): Download the six `deepclust_reps_blast.tar.zst.*` parts and verify publisher MD5 metadata plus local SHA-256 digests.
- [LOGAN.reconstruct_blast_representatives.py](acquisition/LOGAN.reconstruct_blast_representatives.py): Wait for verified parts, reconstruct the BLAST database, validate BLAST/DIAMOND metadata, and publish its prefix. `--discard-archive-parts` removes verified compressed parts only after the decompressor consumes them.
- [LOGAN.search_representatives.py](search/LOGAN.search_representatives.py): Wait for validated reconstruction, search a supplied protein FASTA with DIAMOND using 24 threads by default, E-value ≤0.01 and unlimited targets/HSPs, and retain the command, log, all hit rows and counts in a new output directory.
- [LOGAN.hash_centroids.py](hashing/LOGAN.hash_centroids.py): Stream the split Zstandard FASTA into sorted unique A10/A15/A20 SHA-256 gzip lists with exactly the NR normalization and alphabet mappings. Processes alphabets sequentially (one decompression pass each) to limit simultaneous sort scratch. Uses GNU sort and a compiled streaming helper, retains counts/provenance/logs, removes temporary files, and refuses existing outputs. Requires `zstd`, `g++`, OpenSSL development headers, GNU `sort`, and gzip (uses `pigz` if installed). It does not build binary indexes or run reference comparisons.

Generate comparison-ready lists using VAST for outputs and sort scratch:

```bash
.venv/bin/python scripts/deepclust/hashing/LOGAN.hash_centroids.py \
  --input ${CENTROID_SOURCE_ROOT}/downloads/centroids.dedup.faa.zst.{00,01,02,03,04} \
  --output-dir ${CENTROID_HASH_OUTPUT} \
  --scratch-dir ${SORT_SCRATCH} \
  --alphabet 10 15 20 \
  --threads 24 \
  --sort-memory 96G \
  --compress-sort-temp
```

Outputs are `centroids.A10.sha256.sorted.gz`, `centroids.A15.sha256.sorted.gz`, and `centroids.A20.sha256.sorted.gz`. Compare A10 with NR10, A15 with NR15, and A20 with IPG20 (or a separately supplied legacy NR20). Existing binary references can be streamed back to text with `scripts/reference_hashes/LOGAN.reference_index.py`; their original text lists need not be retained. Full processing requires capacity for the three final lists plus GNU sort spill; the command above is not a claim that current free disk suffices.

`--compress-sort-temp` uses zstd-compressed GNU sort spill files. The production launch uses 96 GiB of sort memory after checking available memory; the script's portable default remains 24 GiB. Progress is logged every ten million proteins.

Configured acquisition roots are `${CENTROID_SOURCE_ROOT}` and `${REPRESENTATIVE_DB_ROOT}`. Check `download.json`, `fasta_verification.json`, and `reconstruction.json` for actual completion before using outputs. DIAMOND with BLAST support is `${TOOLS_BIN}/diamond-blast` (v2.2.8); the older DIAMOND on the original PATH lacks BLAST database support.


`img_vr_cache.py --watch` prepares release-pinned IMG/VR v4.1 metadata in
`${IMG_VR_CACHE}/`. It uses JGI's grouped POST ZIP API
(the single-file GET can return 404 for these files), verifies each original
file against inventory size/MD5, and reuses checksum-addressed objects across
searches. Run under nohup; monitor `status.json`, `metadata_download.log`, and
`metadata_ready.json`. Authentication/network waits reload the shared JGI token;
incomplete POST ZIP transfers restart. The three metadata files occupy 5.74 GB
uncompressed. Protein and nucleotide FASTAs are separate assets and are not
fetched by this metadata helper.


Metaclust bulk acquisition uses four helpers with a shared permanent cache at
`${METACLUST_CACHE}/`: `metaclust_genbank.py` follows
UniParc -> versioned GenBank protein coded_by/IPG and PATRIC parent-scaffold links;
`metaclust_jgi.py` inventories/registers/restores exact original JGI assembly
FASTAs; `metaclust_omrgc_metadata.py` prepares the complete OM-RGC v1 identifier
index; `metaclust_omrgc_contigs.py` retrieves original Tara scaffolds after that
index is ready. Set `--root` explicitly for a new prepared hit set. Launch long
jobs under nohup; inspect each source status/log and the common per-run task DB.
The detailed provider procedures and limitations are in
`skills/deepclust-metaclust/references/memo.md`.


MGnify metadata transfer concurrency can be adjusted while running by atomically
writing `MGnify_cache/metadata_transfer_control.json`, e.g. `{"workers": 8}`.
Supported control values are1–32. Active ranges finish when reducing concurrency;
verified range receipts and file identity remain unchanged. `bulk_status.json`
reports configured/active connections and both recent/average speed. Read the
MGnify skill memo for measured throughput and restart/recovery procedures.


`metaeuk_source_contigs.py --root /path/to/prepared/nucleotide_by_db` retrieves
MetaEuk's original2019_11 Tara target scaffolds from the publisher's checksum-verified
3.54GB FASTA. Its shared cache is `${METAEUK_CACHE}/`.
It matches the target contig before strand/score, preserves complete scaffolds,
and exports all original hit columns in `hits_with_nucleotides.tsv`.

`check_logan_accessions.py --blast hits.tsv --protein-column member_id --verify-http --output fresh_output`
checks only SRA availability in LOGAN, using the existing1.6GB catalogue and live
HEAD requests for contigs and unitigs. It downloads no assemblies. Also accepts
`--accessions runs_or_protein_ids.txt`. Outputs include `runs.tsv`,
`proteins_to_logan.tsv`, HTTP evidence and a summary; `--resume` reuses the same
request's completed checks. A fresh output directory performs a current recheck.
See the `logan-accession-presence` skill and source-specific MetaEuk/SRC memos.

NR accession investigation: `nr_mapping_audit.py --root /path/to/nucleotide_by_db --cache /path/to/request_cache_parent --output /path/to/audit`. Validates protein versions/AA, official IPG groups and direct ELink; checks nucleotide records with full-FASTA fallback, preserves all hit columns, and reports suppressed accessions separately from errors. The source task state remains unchanged.

NR retrieval: `nr_internal_id.py` uses public IPG followed by ID → GLink → ID, then fetches full records using the configured sequence tools. Set `glink_url` in the local site configuration or pass `--glink-url`; supply all other paths explicitly. GLink coordinates are retained as returned. The complete new route needs end-to-end validation.

NR mapping order: public IPG first, then ID → GLink → ID; retain the union. Supply `--public-cache` explicitly; `--workers` controls parallel proteins. IQ is retired and must not be used.

Selected IMG scaffolds: `img_scaffold_retrieval.py` prepares Workspace gene batches,
retrieves full scaffolds through explicit IMG page links/export controls, and
imports official Workspace GFF/mapping plus full FASTA into a reusable scoped cache.
All paths, source snapshot and job inputs are explicit; BLAST rows and AA sequences
are preserved. See [targeted scaffold procedure](../../docs/img-scaffold-retrieval.md). Live targeted export still
requires validation with a usable IMG browser session; portal tokens alone did not
authenticate the tested IMG interface.


## Standalone repository cleanup (2026-11-07)

See ../../docs/tools.md for the retained tool inventory and ../../docs/script-review.json for retired utilities. Workspace/CDP/one-by-one diagnostic probes and automatic full-cache pruning were removed. Their dated investigations remain in the source memos. Source-specific commands above are historical; the root README and --help describe the current standalone interface.


### Audit the report evidence without provider downloads

`audit_report_evidence.py` requires explicit `--search`, `--hash-run`, `--nr-run`,
`--ipg`, `--img-cache`, `--img-inventory`, `--repo` and `--output` paths. It derives
the category-multiplicity histogram from the saved mask histogram, validates
contiguous full-row hashing receipts, joins frozen IMG/VR and IMG/M protein sets,
and audits current indexed eligibility using read-only SQLite queries. Eligibility
is deliberately separate from extracted/validated sequences, and a dated file
inventory is deliberately separate from current provider readiness.

`build_result_manifest.py --config FILE` fingerprints only the artifacts listed in
the external JSON configuration. Each result has an `artifacts` array containing
`path`, optional `role`, `compute_sha256` and `expected_sha256`; the configuration
also supplies `output`. Missing files, historical checksums, metadata-only
fingerprints and freshly verified full-file checksums are separate outcomes.
Large source caches are not silently rehashed. Runtime audit/manifest JSON files
stay beside the data; commit their evidence within `data/project-evidence.json`.

The existing IPG20 conversion receipt is authoritative about its limitations:
it copied digests without protein sequences, and upstream normalization/alphabet
semantics are unverified. An alphabet label on a binary lookup index is not proof
of normalization compatibility. Keep digest-set arithmetic separate from claims
about biological protein absence.


### Acquire IMG/M parents of IMG/VR proviral regions

`acquire_imgvr_parent_projects.py --config FILE` accepts an explicit unresolved
IMG/VR mapping TSV, identifier classes, shared cache, token-file and workdir paths,
inventory/download URLs, timeout/retry/poll settings and a maximum wait duration.
It deduplicates projects by verified native Ga/taxon pairs and keeps the original
BLAST rows and AA fields in `exact_parent_hits.tsv`. It inventories every project
before transfer, pins successful inventories across resume, and records all exact
file IDs, checksums and source-byte estimates.

The independent batch restoration queue is under the configured workdir; the
immutable source files go into the shared IMG cache.
Ready transfers proceed independently of tape restoration. Authenticated service
responses determine access; after rejection, the worker waits for a token-file
change without repeatedly submitting requests. Accepted restoration requests are
persisted and reused. Full project bundles or complete GFF/FNA pairs are retained.

Inventory identity can use exact `metadata.img.analysis_project_id`,
`gold_analysis_project_id` or `gold_id`, with conflicting Ga labels rejected and
taxon identity checked. A bundle named exactly `<taxon>.tar.gz` is accepted only
under that verified identity; `<taxon>_<bin>.tar.gz` is not a full project bundle.
Prefer the complete functional_annotation GFF over feature-specific RFAM/TIGRFAM
GFF files. Extraction only counts full-parent success when the returned scaffold
ID equals the original IMG/VR scaffold under the same taxon. AA identity/CDS
translation remains a separate validation level.

A new login response saved in the protected credentials folder must be explicitly
imported with `jgi_token_refresh.py --import-response ...` to update both OAuth
state and the downloader's token file. Changing the response file alone does not
change the existing access-token file. Once imported, the refresh watcher can
maintain that session using the documented OAuth refresh procedure.


### IMG full-contig retrieval

The downstream search is TBLASTN against full original nucleotide contigs. Reuse
verified source files and preserve whole retrieved records, source identifiers and
all original hit columns. `img_file_selection.py` records source compatibility
rules; RNA-only annotation tracks and incompatible FASTA identifiers cannot
establish the requested protein's original parent contig.


`retrieve_img_requested_contigs.py --config /path/job.json` scans cached source
annotations for supplied IDs and extracts full parent contigs. The configuration
contains explicit `input`, `source_pairs`, `protein_column`, `cache`, and `output`.
The source-pair manifest supplies each project key and exact annotation/nucleotide
version. Outputs are `protein_to_contig.tsv`, `full_contigs.fna`, per-project source
relationships and a completion summary. Source cache contents remain read-only;
no translation or sequence-similarity search is performed.

### Persistent DeepClust accession-to-cluster index

`build_accession_index.py` reads only `f0` and `f2` from the complete sequence
Parquet, retaining accession, cluster and source row-group number. The separate
`SeqIdMapClustId.parquet` has fewer rows and is not used to establish absence.
Use `config/accession-index.example.json` with explicit source, persistent output,
memory, disk reserve and scheduler settings. `prepare --config ...` freezes the
worker and configuration; invoke the frozen `worker.py submit --config ...` to
schedule partitioning, bucket sorting and completion validation in dependency order.

Routing uses the first two hexadecimal characters of MD5(accession UTF-8), solely
to distribute exact strings across 256 buckets. This does not hash protein
sequences or collapse collisions. Every input row is retained, including repeated
accessions and multiple cluster memberships. Source row groups are divided into
disjoint exhaustive ranges. Arrow streams bounded batches into DuckDB; sorted
Parquet buckets expose accession min/max statistics for selective exact lookup.

The completion check verifies source metadata fingerprint, exhaustive row-group
coverage, conserved row counts and output checksums. Source identity includes
path, bytes, modification time and Parquet-footer SHA-256, not a full source-file
SHA-256. SGE dependency release is not treated as success: missing worker receipts
prevent sorting or final publication. Existing partition outputs are never silently
overwritten; failed work requires inspection before an explicit retry.

After `complete.json` exists, run `worker.py lookup --config ... --ids IDs.txt
--output mappings.tsv`. This preserves all matching rows and reports exact misses
as `absent_from_complete_index`. Lookup validates file size and modification time
against the checksum-validated completion receipts, then reads only candidate row
groups. A negative lookup before completion is prohibited. Source sequence bytes
are never read by this index. Intermediate partition files are retained and disk
usage must distinguish them from final sorted buckets.

The external memory budget must leave room beyond DuckDB's buffer manager. The
example keeps DuckDB at `6GB`, requests `h_vmem=12G`, and enforces a maximum
fraction of 0.6 against cgroup v1/v2 limits at startup. On the verified farm,
`h_vmem` limits the whole master process; multiplying it by CPU slots is incorrect.
Use `retry_accession_sort.py` with an explicit recovery configuration for failed
buckets, preserving original frozen workers and complete outputs. See the
[indexing procedure](../../skills/deepclust-retrieval/references/search/accession-index.md)
for memory diagnosis, safe retry conditions and file-count permission.
## Diagnosing full-search versus subset-search omissions

`replay_search_context.py --config /absolute/replay.json --task 1` replays a
completed shard's recorded DIAMOND command, replacing only output/scratch paths
and appending the configured diagnostic options. An SGE array can supply
`SGE_TASK_ID` instead of `--task`. The external JSON contains `output`, `manifest`,
`source_presence`, and `tasks`; each task supplies `name`, `original_receipt`,
and `extra_options`. Preserve the original database, binary, query, reporting
cutoff and statistical database size. Keep unchanged, `--no-ranking`, and
`--gapped-filter-evalue 0` controls separate. Unlimited target reporting does
not imply exhaustive candidate extension.

`summarize_search_context.py --config /absolute/summary.json` validates source
and replay output checksums, checks every expected source shard, compares all
original fields of recovered alignments, and reports any original rows lost.
The configuration supplies `manifest`, `source_presence`, `filtered_only_hits`,
the explicit list of completed replay `receipts`, expected `extra_options`, and
`output`. Report tested
proteins separately from additional replay hits; a replay of affected shards
is not a new complete search of every database volume. The consolidated evidence
and project report contain the measured results and their scope.

Final searches must be fresh complete runs, not mixed replay merges. The user
explicitly prohibited patching search results on 2026-11-12; the patching tool
and its tests were deleted. Use the `scripts/deepclust/search/search_diamond_shards.py`
with `search_settings.no_ranking` explicitly set in external configuration.
For the corrected full search this is `true`. Every worker pins the run manifest,
query, executable and runner. The merger validates each receipt and exact command
against the uniform manifest before publishing. Replays remain diagnostic evidence.

The following helper audits the retained historical diagnostic comparison only;
it does not publish or patch search results:
`refresh_merged_comparison.py --config /absolute/comparison.json` recomputes
accession and literal whole-sequence sets after publication. Supply `merged_hits`,
`sequence_cache`, `sequence_cache_receipt`, `expansion`, `filtered_hits`,
`source_presence`, `selection_manifest`, and a fresh `output` directory. It
validates the original sequence-cache checksum, retrieves every added protein
from the selected source BLAST volume, verifies exact titles/lengths and shared
Parquet sequences, and saves all added sequences with source OIDs. It distinguishes
extra accession aliases from genuinely new sequences and derives replay scope
from the source-selection manifest. It performs no new DIAMOND search.


### All-protein MGnify metadata index

`providers/mgnify/mgnify_global_index.py --config /absolute/index.json` builds a
compact index over every protein ID in the local release. Use
`config/mgnify-global-index.example.json`. Its one integer column contains unique
protein-ID/source-block references; full metadata stays in the original Parquet.
The `scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only` uses it through MGnify provider
settings `global_index`, `metadata_parquet` and `mapping_batch_size`. Both index
and source identities must match a completed receipt. See the workflow guide for
storage planning, failure reporting and occurrence scope.

For live HMM plots after checkpoint restarts, use
`plot_hmm_model_scores.py` with `input_format: hmmscan_run`, explicit `run`,
`checkpoint_root` and `expected_shards`. It selects one coherent result per
shard and verifies disjoint repaired-prefix/suffix records. Original-file glob
mode cannot include live continuation results. See the HMM library skill for
configuration and validation scope.

`providers/mgnify/mgnify_first_scaffolds.py --config CONFIG` builds the compressed
first-assembly intermediates for SQLite conversion. Compile `src/deepclust/mgnify_first_scaffolds.cpp` with C++20
against the deployment's Arrow, Arrow Compute and Parquet shared libraries;
the checked deployment uses Arrow 26. Supply the binary, its SHA-256, source
identity and footer-derived bounds in `config/mgnify-first-scaffolds.example.json`.
The native reader writes the first row per scaffold ID and every numeric
protein–contig pair during one source scan. Two parallel sorts then publish
the indexed tables and delete validated unsorted intermediates. Use
`mgnify_scaffold_index.ScaffoldIndex` for batch lookup. See
`docs/mgnify-database-structure.md` for selection scope, storage and restart.
For a waiting benchmark, set `builder_lock_file` to this builder's `pipeline.lock`.

### Two-table MGnify SQLite index

`providers/mgnify/mgnify_sqlite_index.py --config CONFIG` converts the existing
sorted scaffold/link tables into one SQLite file, collapsing identical links.
Compile `src/deepclust/mgnify_sqlite.cpp` with C++20, Arrow/Parquet and SQLite3.
Pass binary, source, scratch, cache paths and runtime settings explicitly using
`config/mgnify-sqlite-index.example.json`. The configured deletion option removes
only the two input index Parquets after validation; original metadata stays.
Use provider `sqlite_index` and `sqlite_cache_kib` for batch metadata lookups.
See `docs/mgnify-database-structure.md` for schema, storage and validation limits.

### HMM full-cluster follow-up

`hmm/plan_hmm_cluster_members.py --mode census|audit|pilot|followup --config CONFIG`
counts representative-selected cluster members, independently audits NMEMBER
against Parquet f2 rows, runs a bounded real-cluster streaming pilot, and waits
for completed representatives before preparing/submitting the full scan.
Use `config/hmm-member-followup.example.json` for the controller. Its separate
control JSON requires `tasks`, `submit` and `file_count_explicitly_approved`;
only set approval after the disclosed file count is authorized. The configured
audit receipt must verify the same source and report zero count discrepancies.
Both representative completion and validated merged hits are prerequisites.

The existing extractor streams original f0/f1 sequence records selected by f2
cluster ID; no intermediate FASTA is written. `--plan-balance members` balances
whole, contiguous clusters by indexed sizes. The census output separates
index-reported sizes, actual unindexed counts, absent IDs and pilot provenance.
The direct audit writes every expected/observed count discrepancy. Record counts
are not claims of unique sequence hashes or confirmed family membership.

The NR extension A20 scanner in `hashing/scan_nr_a20.py` streams NR FASTA through the existing `src/deepclust/fasta_sha256.cpp` helper and writes compressed, headerless `sha256<TAB>protein_accession` rows for every NR defline. All input paths and task settings are explicit; `hashing/snapshot_nr_volumes.py` prepares the volume list and size/mtime fingerprints, and `hashing/nr_extension_preflight.py` checks existing DeepClust hash metadata and one NR accession. These scripts only produce NR hashes and accessions: sorting, joining the workers, and comparing against the DeepClust digest set are separate steps. A failed task leaves a partial output; review it before retrying. The two-accession real-record check validates alias retention for that record; it does not establish completion of the full scan.

`src/deepclust/compare_nr_a20.cpp` takes sorted, unique NR `sha256<TAB>accession` rows on standard input and streams them against a sorted, unique gzip file of DeepClust SHA-256 values. It writes gzip rows and counts for NR digests absent from DeepClust, checking the order and format of both streams. Compile with C++17 and zlib. A real NR record with two accession aliases was checked against a three-hash slice of the actual DeepClust list; that slice check does not establish absence from the complete list.
