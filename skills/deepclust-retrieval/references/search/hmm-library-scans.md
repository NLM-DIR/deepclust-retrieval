# Multi-model HMM-library scans

Keep each scan's model library, configuration, input fingerprints and results
in its configured output directory. Use the consolidated evidence record to
locate a particular experiment. Scheduler IDs and live status belong in the
run's `submission.json`, status files and completion receipts, not in this guide.

For a multi-model library, `hmmpress` creates four binary indexes beside the HMM
text. `scripts/deepclust/search/search_hmm_shards.py` supports `engine: hmmscan`; use explicit settings in
`config/hmm-library-scan.example.json`. Stream BLAST volumes through the configured
length filter into the pressed library, once per volume, without an intermediate
FASTA. Select the model cutoff and input filter explicitly. A diagnostic test
is not approval for production parameters.

Choose concurrency from the number of database volumes, available farm capacity
and the user's resource limits. Estimate all output/log/receipt files across
the run before submission; request permission when the count reaches thousands.

The user-approved default worker runtime is seven days (`h_rt=168:00:00`).
Set it explicitly in the external scheduler configuration for new HMM runs and
retries, unless the user requests another limit. Verify that the selected queue
accepts it. Preserve the actual original limits in frozen run manifests and
submission receipts. A configuration edit does not extend a running job.
The original runner checkpoints completed shards. For a stopped physical-BLAST
`hmmscan` shard, `scripts/deepclust/hmm/resume_hmmscan.py` can now continue from an accession checkpoint.
This does not apply to `hmmsearch` or streamed Parquet inputs.

## Accession checkpoints and timeout continuation

For user requests such as **status**, **update**, **progress**, **jobs and hits**,
run the maintained `scripts/deepclust/hmm/report_hmm_progress.py --config CONFIG`
procedure. Locate the experiment configuration in the corresponding live-progress
record of `data/project-evidence.json`; the recombinase record is
`Recombinase_HMM_live_progress`. Do not substitute the completed-shard count for
overall progress. The command resolves each last-hit accession to its original
BLAST position, checks live scheduler state, and compares with the last requested
snapshot. Report before/after values and differences for input positions, hit
rows, unique protein IDs, completed/running shards, and newly finished shards.
Use last-hit positions as lower bounds; their interval change is not an exact
throughput measurement because sparse hits and buffering can cause jumps.
Unchanged last-hit accessions do not establish a stalled worker.

The procedure maintains one latest JSON and one append-only JSONL history file,
not per-shard snapshot files. Continuations use repaired prefixes plus separate
suffix tables until completion, preventing duplicate checkpoint rows. Rewinds
are reported explicitly. It changes no scheduler or scan state. The consolidated
repository evidence remains the only repository statistics file. Use
`config/hmm-progress.example.json` for a new experiment; bootstrap only from
documented prior counts and timestamps, never guessed values.

Never cancel a running shard to install checkpoint support. The user requested
waiting for actual timeouts and preserving every original partial file.
`scripts/deepclust/hmm/resume_hmmscan.py inspect --run RUN --task TASK` finds the last accession present
in complete rows of both raw hit and domain tables. An explicit `--accession`
can select an earlier common boundary. It verifies the exact accession in the
original fingerprinted BLAST volume. The numeric OID is internal seek metadata,
not the public checkpoint identity.

`resume --config CONFIG --task TASK` refuses live jobs and completed shards.
It writes repaired prefix copies containing only complete queries before the
boundary; the original torn files remain byte-for-byte intact at their original
paths. A tiny BLAST alias with FIRST_OID/LAST_OID streams from the checkpoint
accession through the volume end. The boundary protein is searched again because
its model/domain rows may be only partially flushed. New rows go into separate
suffix files. No preceding protein FASTA is read or dumped. Index offsets supply
prefix length exclusions, preserving global within-volume OIDs.

The continuation keeps the original HMMER binary, model, threads, GA thresholds,
length rule and `-Z` value. It validates suffix counts and completion markers,
then publishes the disjoint prefix-plus-suffix result with new checksums and a
continuation receipt. The original merger validates these receipts normally.
This is continuation of the same search, not selective addition of diagnostic hits.

The timeout controller is submitted dependent on the original array. It checks
SGE accounting for configured abnormal exit statuses at the original runtime
limit, excluding user deletions, successful jobs and early failures. Ambiguous
failures remain unresolved; the merge is held. Retries request seven days from
external configuration. Submit retries held and create a new merge job with
those dependencies, then release the new jobs. Keep the old merge user-held.
The farm rejects `qalter -hold_jid`; do not rely on modifying its dependencies.
No qdel is used. A conservative file-count guard stops before
creating thousands of files without explicit permission.

Honor the explicit `excluded_tasks` list in continuation configuration. The
controller must not submit these shards after timeout, and the resume worker
also rejects them. An excluded incomplete shard still blocks the final merge;
a separate experiment is not automatically substituted into the original run.
When updating a waiting controller, verify it is not running, hold it during the
change, preserve its earlier source/configuration and checksums, validate the
new configuration, then release only that controller back to its dependencies.
Never stop or replace the active scan workers to apply a retry exclusion.

Real farm fixtures on BLAST v4 and v5 tested differently truncated hit/domain
buffers, incomplete final lines, X, and length exclusions before/after the
checkpoint. Resumed normalized hit and domain checksums exactly matched the
uninterrupted baseline; original partial files were unchanged. See
`Recombinase_HMM_checkpoint_resume` in the consolidated evidence and
`tests/run_hmm_checkpoint_smoke.py`. The scope is the supported deterministic
hmmscan command, not arbitrary HMMER configurations. New continuations use a
fresh attempt directory; an existing attempt is never overwritten automatically.

## Performance of small model libraries

Do not assume that multiple hmmscan worker threads accelerate a small library.
The installed HMMER 3.4 source assigns models in blocks of 1,000, opens the
library for each query protein, and creates/joins worker threads per query.
A 68-model library supplies only one nonempty block. The recombinase diagnosis
found substantial thread/read/seek overhead and less than one CPU core used per
task despite five requested HMMER threads. Live node probes did not show disk
saturation or active swapping; Linux physical-read counters alone do not exclude
NFS metadata latency. Detailed measurements are in
`Recombinase_HMM_performance_diagnosis` in the consolidated evidence.

The farm benchmark compared shared/local model files and `--cpu 5`/`--cpu 0`
on the same bounded protein sample plus model-consensus controls. Serial mode
with local models was 3.37 times faster in this test; both repeats produced
identical normalized sequence-hit and domain records. This is a sample result,
not a whole-database runtime guarantee. Evidence is retained in
`Recombinase_HMM_optimization` in the consolidated evidence file.

For an independent same-accession experiment, use
`prepare_hmm_accession_suffix.py` with explicit `source_run`, `source_task`,
`start_accession` and a new output directory. It includes the checkpoint query,
preserves source fingerprints and model identity, and leaves the original scan
untouched. Never merge such differently configured experiment outputs into the
original run. `compare_hmm_run_progress.py` measures both runs over one interval;
unchanged buffered hit tables make that speed estimate unavailable. A controlled
benchmark on the same suffix input avoids unequal-input comparisons. Do not
compare a fresh short suffix sample against the original job's long-term average
and call the difference a restart speedup. Protein composition can change sharply
within one shard. Check concurrent progress in the corresponding source region;
label last-hit movement as buffered and approximate. Honor a requested stop when
no useful speed benefit is observed, and leave the original job untouched. The
checkpoint-region benchmark measured 2.68 times faster execution, with exact
normalized hit/domain agreement; it is not a full-run timing guarantee.

If needed, `sample_hmm_input.py` briefly observes stdin headers on the worker
node, detaches its tracer, and verifies HMMER remains alive. Trace overhead and
small read-ahead buffers mean the resulting accession/OID rate is approximate.
Do not signal the HMMER process or describe a zero hit-file growth rate as zero
protein processing. If the source node refuses diagnostics, report the limitation
and use a controlled same-input benchmark instead of inventing a live speed ratio.
See `Recombinase_shard12_optimized_comparison` in the consolidated evidence.

The runner now supports `hmm_threads: 0` and `model_storage` with
`mode: node_local` and an explicit `scratch_env`. Serial mode requires three
slots for search, filter and producer. Model text and four pressed indexes are
verified against frozen fingerprints, copied to private job scratch, verified
again and removed on normal or handled-exception exit. Protein FASTA remains a
stream. Preserve existing frozen runs; a new configuration requires a new run.

Count temporary model copies in file-count permission estimates. The conservative
53-shard estimate is 1,148 files including 265 temporary model files. Do not set
`file_count_explicitly_approved` without the user's specific authorization.
Do not infer a live runtime extension from editing the seven-day configuration.

hmmscan E-values use the number of HMMs, not the number of protein representatives.
Record that difference from hmmsearch explicitly. GA cutoffs are per-model
sequence/domain bit-score thresholds. Retain raw scan tables and normalize
identifiers so protein is target and HMM is model. The trailing scan description
belongs to the model. Do not transpose coordinates or treat a model description
as a protein annotation.

Freeze all model/index files, software/configuration and input fingerprints.
Require successful extraction/filter/scan exit codes, reconciled record counts,
native completion markers and every shard receipt before merging. Use the
configured model-specific cutoffs consistently across all shards; do not combine
results from different settings. A completed synthetic fixture does not establish
production completion or a reliable whole-database runtime estimate.

The recombinase example's source identity, approved parameters, validation and
run locators are in `Recombinase_HMM_library_20261113` in
`data/project-evidence.json`. Read that record and live receipts for status.

Keep procedures general and completed scientific results scoped to their inputs.
Update the canonical report source and rebuild the topic PDFs/master directory
with `tools/build_project_report.py` when methods or verified results change.

For score plots, use `scripts/deepclust/plots/plot_hmm_model_scores.py` with explicit
external configuration. For live runs with restarted shards, set
`input_format: hmmscan_run`, `run`, `checkpoint_root` and `expected_shards`.
The plotter uses the progress reporter's table selection: a completed shard's
published table, otherwise its repaired checkpoint prefix plus live suffix,
otherwise its original partial table. It verifies checkpoint/run identity and
prefix checksums and rejects proteins present in both prefix and suffix. This
avoids counting the original stopped table again. Torn final lines are excluded.
Do not use original-file globs after continuations begin. Independent optimized
experiments remain outside the main-run plot unless explicitly reconciled.
 Label live snapshots partial, use full-sequence scores,
and preserve per-model bins/fingerprints in the consolidated evidence. After the
validated merge completes, rebuild the same PNG from the merged hits and verify
the completion receipt's checksum and row count. Do not leave an interim plot
labelled as the final distribution.
When a source-database chart is configured, rebuild it from the same snapshot.
For completed full-cluster scans, use a separate explicit output/evidence key
and set `protein_scope` to full cluster members; preserve the representative
figures. Aggregate exact score frequencies for histogram bins and medians,
rather than keeping one score object per hit. Unique protein IDs still require
exact accession sets in memory; review available memory before full-set plotting.
No sequence export or database copy is needed.
Report unique protein IDs separately from protein–model rows, use the established
DeepClust source-label classification, and retain counts in the consolidated
evidence. IMG/VR membership must not be inferred from IMG prefixes alone.

Per-model panels show a gray total-count histogram above separate source-database
score-profile rows on common bin edges. Set `database_row_normalization` to
`within_source_peak`: each row is scaled to its own largest bin, with its total
hit count printed at right. Explain that row intensity does not compare absolute
abundance between databases; empty rows mean no hits.
Use the explicit `database_colors` mapping in the plot configuration; preserve
the same color across all panels, the shared legend and decreasing-hit order.
The per-source bin counts must sum exactly to each original histogram. Update
both live and final configurations, including any waiting plot-only process.

## Representative-to-member follow-up

When the user requests automatic post-run cleanup, schedule
`scripts/deepclust/hmm/cleanup_hmm_run.py --run RUN` dependent on the merge job.
The cleanup checks the successful merge, final-output hashes and every shard
receipt; it preserves raw hit/domain data in validated consolidated gzip
archives before removing the corresponding per-shard tables. It removes only
recognized run-owned temporary files, keeps final tables, logs, exclusions,
configuration and receipts, and records a cleanup receipt. A failed or missing
merge must cause no source deletion. Confirm the exact run and retention policy
before scheduling; do not alter or cancel active scan jobs.

For concatenated raw `hmmsearch --tblout` representatives, the extractor accepts
`--hits-format hmmsearch`. The Parquet runner supports explicit
`hmmsearch_multimodel` and `hmmsearch_settings` (`E`, `domE`, `Z`, `domZ`),
streaming the same selected cluster partition once per HMM. It verifies cluster
sizes and filter counts for each pass; it does not hash each member stream.
See the repository's `scripts/deepclust/README.md` for configuration and the
performance/storage tradeoff. This is distinct from GA-cutoff hmmscan.

Use `scripts/deepclust/hmm/plan_hmm_cluster_members.py --mode census|audit|pilot|followup
--config CONFIG` for the requested member-scan procedure. Count distinct hit
representative IDs once across models, join the cluster-ID index and sum
NMEMBER. Label that as an index-reported member-row total, not an independent
count of sequences or proven recombinases. `audit` independently reads the f2
cluster column and reconciles every requested index size; preserve discrepancies.
Unindexed representatives require exact f2 checks, not an assumed singleton.
Count dictionary indices where available to avoid expanding repeated strings.
Parallel metadata readers must be separate per thread with prebuffering disabled;
sharing a prebuffered Parquet reader caused a ReadRangeCache error in a live test.

`pilot` reuses the existing frozen Parquet streaming runner for a bounded real
cluster. Preserve the full model library and GA thresholds, -Z model count, X
policy and length limit. Verify the original representative's scores and E-values.
No protein FASTA is written. `followup` waits for all source shards and a valid
merged receipt, builds the final cluster plan, freezes inputs and submits only
when the control file authorizes submission and its file count. Do not infer
approval from elapsed time. Keep all machine paths/settings external.

Use member-weighted contiguous cluster partitions (`--plan-balance members`) to
balance work while preserving locality. An unindexed cluster's weight of one
is only a scheduling estimate; extraction establishes its actual size. Each
worker retains only its assigned hit rows, and the merge checks full disjoint
cluster coverage. Results include all matching models for every member, not
only the model that selected its representative. Preserve raw/normalized/merged
results under the current runner policy unless the user authorizes changed
retention. Distinguish real pilot measurements, provisional index totals, direct
row-count validation and final complete-run counts.
