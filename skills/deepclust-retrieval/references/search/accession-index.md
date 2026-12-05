# Persistent accession-to-cluster indexing

Use `scripts/deepclust/indexing/build_accession_index.py` with external configuration
based on `config/accession-index.example.json`. Read only `f0` (accession) and
`f2` (cluster) from the complete sequence Parquet; retain source row groups,
duplicate rows and multiple memberships. The smaller `SeqIdMapClustId.parquet`
cannot prove absence from the complete sequence population.

## Storage design comes before the build

Apply the shared batch contract's storage review before indexing. Determine
whether the original file already exposes usable block/page offsets. A protein
lookup index should store the protein key and minimum source locator, not a
second copy of scaffold names, lengths, assemblies or sequences. Deduplicate
repeated key/block pairs when the same source block can supply all occurrences.
Pilot the design, estimate final and peak spill storage at full population size,
and set explicit resource ceilings before launching. Measure lookup time as well
as size; distinguish index-search time from decoding the original source blocks.

## File count requires permission

Estimate files across every worker and stage, including fragments, spills, logs
and receipts. Ask permission before creating thousands of files; permission to
build an index does not authorize an undisclosed file count. Explain size,
location, retention and a fewer-file alternative. Stop an unexpectedly prolific
producer and ask before continuing. Do not delete source data or other caches.

MD5's first two hexadecimal digits route exact accession strings to 256 buckets;
this is not a protein-sequence hash. Writer eviction can create many tiny files:
the open-writer allowance must cover buckets and worker threads. The example uses
1,024 open writers and a 65,536-row flush threshold. Measure actual file count in
a bounded pilot. Final output has 256 sorted buckets; estimate intermediates
separately.

## Memory headroom

DuckDB `memory_limit` does not cover every Python, Arrow, allocator and query
allocation. Its official [OOM guidance](https://duckdb.org/docs/current/guides/performance/oom)
recommends budgeting 50–60% of available process memory when external memory
killing occurs.

The verified NCBI farm applies `h_vmem=6G` as a **6 GiB cgroup ceiling for the
whole master process**, even with two CPU slots. Do not multiply this ceiling by
slot count or use the node's installed RAM as the job allowance. Read
`/proc/self/cgroup` and the corresponding `memory.limit_in_bytes` (v1) or
`memory.max` (v2), including tighter ancestors. An unlimited RLIMIT_AS does not
mean the cgroup is unlimited.

For DuckDB `memory_limit=6GB`, the corrected example requests
`h_vmem=12G,m_mem_free=4G` with two slots. DuckDB GB is decimal; the observed SGE
G ceiling is binary. `m_mem_free` reserves scheduler capacity separately from the
cgroup limit. Keep resource settings in external configuration.

The startup preflight rejects a DuckDB budget above `max_memory_fraction`
(example: 0.6) of the finite cgroup ceiling. If no finite cgroup is visible, it
cannot prove scheduler headroom: verify the execution environment separately.

## SIGKILL recovery

1. Compare completion receipts with running/pending task IDs. Empty logs are not
   success. Exit 137 means SIGKILL, not necessarily OOM. Inspect accounting, peak
   RSS, cgroup limits and available node messages. Virtual memory (`maxvmem`) is
   not resident memory (`ru_maxrss`).
2. Hold new starts while preserving running jobs and completed buckets. Keep
   final validation on a user hold until retry dependencies are attached.
3. Increase the limiting resource and verify `qstat -j`. SGE rejected increasing
   consumable `m_mem_free` while tasks ran, but accepted increasing nonconsumable
   `h_vmem` while retaining the reservation. Per-task resource changes were also
   rejected. Check return codes; never release a hold after a failed modification.
   Already-running processes may retain their original cgroup ceiling.
4. Use `retry_accession_sort.py` with an explicit failed-task list and frozen
   worker checksum. It checks memory headroom, refuses a still-running original
   task, preserves verified complete buckets, and refuses published output without
   a receipt. Only the failed bucket's unpublished partial file and spill directory
   are cleared for retry. Existing partitions are not rebuilt.
5. Validate one failed bucket first with resource monitoring, including its actual
   cgroup ceiling and output receipt. Then retry the remaining failures. Estimate
   recovery file count separately; ask permission if it reaches thousands.
6. Attach sorting and retry jobs as finalizer dependencies before releasing its
   user hold. Require `complete.json` before accepting negative lookup results.
   This farm's JSV also rejected changing `hold_jid` on an existing job. In that
   case submit a replacement finalizer with both dependencies in its initial
   `qsub`, verify them using `qstat -j`, then cancel the old held finalizer. Do not
   release the old finalizer with incomplete dependencies.

Record scheduler overrides and recovery receipts without changing the original
frozen manifest/configuration. Extract recent accounting lines for the exact job
to one small file and use `qacct -f`; avoid repeated full accounting-history scans.
A tail can omit older tasks, so disclose its scope and enlarge it if necessary.

The canonical statistics and operational evidence belong in
`data/project-evidence.json`. Completion verifies row conservation, exhaustive
source row-group coverage, sorted statistics and output checksums. Source identity
uses size, mtime and Parquet-footer SHA-256, not full-file SHA-256. A completed SGE
dependency alone is insufficient proof of successful indexing.
