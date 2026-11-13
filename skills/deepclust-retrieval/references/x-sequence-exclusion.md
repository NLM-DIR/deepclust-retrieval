# User-requested X exclusion and counting

On November 13 the user explicitly requested: exclude ALL proteins with X from
the HMM scan. Check the original sequence, case-insensitively. Keep all retained
residue symbols unchanged. This overrides the earlier terminal-trimming and
50%-X suggestions. Do not silently apply this rule to unrelated searches.

The two audit scopes are the sequence Parquet column f1 and the representative
BLAST set. Do not substitute the larger all-member BLAST set. Count each row or
representative record once if any X occurs. The user subsequently explicitly requested counts above 100,000 residues.
Keep that diagnostic separate from the X-only exclusion policy; the optional
length threshold is external configuration, not a new search filter.

`src/deepclust/filter_fasta_x.cpp` streams original FASTA records and excludes
whole X-containing records, optionally writing one compressed accession report.
It emits only X-free original sequences for HMMER. `search_hmm_shards.py` freezes
the executable and configuration, validates extractor/filter/HMM exits and
record counts, and merges only receipts from one uniform run. Runtime paths,
workers and scheduler settings remain external. No full FASTA copy is retained.
`count_parquet_x.py` scans only the configured Arrow sequence column in disjoint
rowgroup partitions, with durable task counts and final total-row validation.

Preserve counts and validation in data/project-evidence.json and the canonical
PDF. Keep per-job receipts in shared storage. Exact current jobs/configurations
are in evidence record DeepClust_X_exclusion_audit_20261113. Every X-containing
protein is excluded by user policy, not asserted to be biologically invalid.
