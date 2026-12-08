# Representative HMM length filter and Parquet length count

Consult the experiment status in the consolidated evidence before continuing
work. Do not resume a stopped project without a new user instruction.

Latest user instructions on November 13 supersede the earlier X exclusion:
exclude only proteins longer than 100,000 residues, allow X, and stop X
counting/listing. Do not trim sequences. Do not apply this search filter to
unrelated workflows without instruction.

`src/deepclust/filter_fasta_length.cpp` streams whole FASTA records, preserves
retained symbols, and writes one compressed length-exclusion table plus counts.
Its arguments are LENGTH_LIMIT REPORT.json EXCLUDED.tsv.gz; the threshold is
external configuration. Exactly 100,000 residues is retained. There is no
X-specific counter or exclusion mode.

`scripts/deepclust/search/search_hmm_shards.py` freezes the filter/configuration/model, validates all
pipeline exit codes and record counts, and merges only one uniform run.
A changed filter requires a fresh complete search, never mixed old/new shards.
Runtime paths, workers and resources are external JSON. No extracted FASTA is
retained. Sequence and independent-domain E-values use the original global
representative count; conditional domain E-values are labeled shard-local.

Use the user-approved seven-day worker limit (`h_rt=168:00:00`) in external
configuration for new HMM searches and retries unless another limit is requested.
This also applies to streamed cluster-member HMM searches. Completed shards are
reusable; an interrupted shard currently has no within-shard resume checkpoint.

`scripts/deepclust/audit/count_parquet_lengths.py` reads only the sequence column in nonoverlapping
rowgroup partitions. It counts original stored lengths, one count per row,
without deduplication. Optional `resume_from_run` imports only length checkpoints
after verifying source fingerprints, threshold, partitions, manifest and row
counts. Stop the source job before importing checkpoints; never import X-only
checkpoints, which lack length counts. No per-protein files are created.

Scientific results and validation belong in the consolidated evidence and
canonical report. Keep launch identifiers, paths and live progress in the evidence
and run receipts. Inspect those receipts before reporting completion.

For HMM validation of every member in selected clusters, the user explicitly
requires on-the-fly Parquet streaming, no intermediate FASTA, and allows 50–100
parallel farm jobs. Set the task count explicitly and build one shared metadata plan with
`LOGAN.expand_diamond_hit_clusters.py --hits-format hmmer --prepare-plan-tasks N`.
Then use `scripts/deepclust/search/search_hmm_shards.py prepare-parquet` with explicit configuration,
followed by `submit`. Workers select disjoint whole clusters, read the planned
Parquet rowgroups, and pipe original full sequences through the length filter
into HMMER. Only results, validation counts, exclusions and logs persist.

The selected representative's score is not a member score. Validate all requested
clusters, indexed member counts, extraction/filter/HMMER record totals and all
required completion receipts before publishing the merged result. The statistical
search-space size must be explicit and common to every task; do not silently
choose a per-task size. See `config/hmm-parquet-stream.example.json` and the
streaming section in `scripts/deepclust/README.md`.
