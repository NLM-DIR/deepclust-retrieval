# Multi-model HMM-library scans

The recombinase project is separate from the stopped terminase project. Source:
`/home/tolstoy/DEEPCLUST.dir/bork.68subfam.hmm.gz`. Its model library, indexes and
receipts are under `/netmnt/vast01/cbb01/tolstoy/deepclust/searches/recombinase_hmm_reps_20261113/`.
The user requested all DeepClust representatives and direct streaming without
intermediate FASTA. Inspect the current manifest rather than assuming completion.

For a multi-model library, `hmmpress` creates four binary indexes beside the HMM
text. `search_hmm_shards.py` supports `engine: hmmscan`; use explicit settings in
`config/hmm-library-scan.example.json`. Stream BLAST volumes through the length
filter into the pressed library, once per volume. The production cutoffs and
length filter are user choices; do not infer approval from a diagnostic test.
Use 53 physical representative shards, within the user's 50–100 parallel range.
Keep all file counts below 1,000 or request explicit file-count permission.

hmmscan E-values use the number of HMMs (68 in this library), not the number of
protein representatives. Record that difference from hmmsearch explicitly.
GA cutoffs are per-model sequence/domain bit-score thresholds. The runner retains
raw scan tables and normalizes identifiers so protein is target and HMM is model;
the trailing scan description belongs to the model. Do not transpose coordinates
or treat a model description as a protein annotation.

Freeze all model/index files, software/configuration and input fingerprints.
Require successful extraction/filter/scan exit codes, input/exclusion count
reconciliation, native completion markers, and every shard receipt before merge.
Keep project statistics in `data/project-evidence.json`. The canonical Markdown
is the report source; `tools/build_project_report.py` produces smaller topic PDFs
and a master directory at `reports/project_report.pdf`. Update memos and report
status when jobs start or finish. A completed synthetic fixture is not a completed
production scan or a reliable whole-database runtime estimate.

Current recombinase production settings were explicitly approved: model-specific
GA, X allowed, length >100,000 excluded. Array 1769107925 and dependent merge
1769107926 were submitted on November 13 at 14:43 EST. The run is under
`recombinase_hmm_reps_20261113/run`; check current receipts for status.
