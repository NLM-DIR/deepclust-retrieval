# Multi-model HMM-library scans

Keep each scan's model library, configuration, input fingerprints and results
in its configured output directory. Use the consolidated evidence record to
locate a particular experiment. Scheduler IDs and live status belong in the
run's `submission.json`, status files and completion receipts, not in this guide.

For a multi-model library, `hmmpress` creates four binary indexes beside the HMM
text. `search_hmm_shards.py` supports `engine: hmmscan`; use explicit settings in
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
The current runner checkpoints completed shards, not individual proteins:
an interrupted shard must restart from its beginning.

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

Benchmark `--cpu 0` and local model-library storage on identical bounded inputs
before choosing future settings. Verify hit/score agreement. Do not promise a
speedup without measurement or modify active production settings without user
authorization. The present runner rejects zero threads and would need a tested
change before using serial mode through its production configuration.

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

For score plots, use `scripts/deepclust/plot_hmm_model_scores.py` with explicit
external configuration. Label live snapshots partial, use full-sequence scores,
and preserve per-model bins/fingerprints in the consolidated evidence. After the
validated merge completes, rebuild the same PNG from the merged hits and verify
the completion receipt's checksum and row count. Do not leave an interim plot
labelled as the final distribution.
When a source-database chart is configured, rebuild it from the same snapshot.
Report unique protein IDs separately from protein–model rows, use the established
DeepClust source-label classification, and retain counts in the consolidated
evidence. IMG/VR membership must not be inferred from IMG prefixes alone.
