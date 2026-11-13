# Representative HMM length filter and Parquet length count

Latest user instructions on November 13 supersede the earlier X exclusion:
exclude only proteins longer than 100,000 residues, allow X, and stop X
counting/listing. Do not trim sequences. Do not apply this search filter to
unrelated workflows without instruction.

`src/deepclust/filter_fasta_length.cpp` streams whole FASTA records, preserves
retained symbols, and writes one compressed length-exclusion table plus counts.
Its arguments are LENGTH_LIMIT REPORT.json EXCLUDED.tsv.gz; the threshold is
external configuration. Exactly 100,000 residues is retained. There is no
X-specific counter or exclusion mode.

`search_hmm_shards.py` freezes the filter/configuration/model, validates all
pipeline exit codes and record counts, and merges only one uniform run.
A changed filter requires a fresh complete search, never mixed old/new shards.
Runtime paths, workers and resources are external JSON. No extracted FASTA is
retained. Sequence and independent-domain E-values use the original global
representative count; conditional domain E-values are labeled shard-local.

`count_parquet_lengths.py` reads only the sequence column in nonoverlapping
rowgroup partitions. It counts original stored lengths, one count per row,
without deduplication. Optional `resume_from_run` imports only length checkpoints
after verifying source fingerprints, threshold, partitions, manifest and row
counts. Stop the source job before importing checkpoints; never import X-only
checkpoints, which lack length counts. No per-protein files are created.

Current counts, jobs and validation belong in `data/project-evidence.json` and
the canonical report. Inspect live receipts before reporting completion.
