# Recover selected MGnify request errors

`retry_mgnify_errors.py` retries a fixed snapshot of `status='error'` tasks while
the main retrieval worker continues. It reuses the same HTTP and assembly caches,
shared host pacing and exact occurrence metadata. It does not reset `pending`,
`downloaded`, absent-in-release, or assembly-mapping classifications.

For a new recovery batch:

```bash
python scripts/deepclust/providers/mgnify/retry_mgnify_errors.py \
  --root /data/run/nucleotide_by_db \
  --mgnify-cache /cache/MGnify_cache \
  --snapshot /data/recovery/errors.json --capture-errors \
  --output /data/recovery/retry --workers 2 --apply
```

`--capture-errors` reads the current error rows and refuses to overwrite an
existing snapshot. To retry an existing snapshot, omit that flag. Omit `--apply`
to resolve without updating live task state. Every job/cache/output path and the
worker count are explicit. HTTP attempts, timeouts, pacing, transient status
codes and backoff live in `runtime_defaults.json` under `nucleotide_common.py`.

Results and individual HTTP statuses are written to `results.json` and
`http_attempts.jsonl`; `summary.json` records final counts. Successful nucleotide
records are merged into the existing contig store and task database. The merge
requires the original error status, expected protein, error detail and existing
links to be unchanged. It uses short SQLite transactions, unique temporary FASTA
names, nucleotide hash checks, and preserves any existing partial links. A task
changed by another worker is not overwritten. Failed retries leave the original
task unchanged and retain diagnostics in the audit. `recovered_contigs.fna`
provides the recovered records immediately; the main worker's aggregate export
is refreshed when that worker normally exports its results.

The client retains the final HTTP status and URL after retry exhaustion, and the
resolver tries remaining official occurrences. Transport failures remain request
errors; do not classify them as unavailable source data.

The main worker takes its pending-task list at startup. It does not periodically
requeue failures from the same run. Use the targeted command above; avoid
`--retry-unresolved` for this purpose because it also resets non-error unresolved
classifications. Running Python workers retain their already loaded code; updated
code takes effect in new workers. Preserve an active worker's deployment files
and use the canonical checkout for future launches.

## Partial results and exact ENA fallback

Audit every requested official occurrence, not only protein task statuses.
A task can contain both successful records and failed occurrences. Streamed-body
failures are retried without publishing truncated input; the resolver retains
partial results and typed diagnostics. See consolidated evidence records
`mgnify_error_recovery` and `mgnify_complete_occurrence_recovery_20261109`
for the historical repair outcomes.

For a reviewed set of historical classifications or incomplete downloaded tasks,
write exact input protein IDs to a file, then capture only those IDs:

```bash
python scripts/deepclust/providers/mgnify/retry_mgnify_errors.py \
  --root /data/run/nucleotide_by_db --mgnify-cache /cache/MGnify_cache \
  --snapshot /data/recovery/selected.json \
  --capture-status needs_MGnify_processed_assembly_download \
  --capture-status downloaded --protein-list /data/recovery/proteins.txt \
  --output /data/recovery/retry --workers 4 --apply
```

Capture refuses missing IDs, inappropriate states and an existing snapshot.
Retries use a compare-and-swap against the complete captured task state. Merge
by official occurrence identity (assembly, exact contig ID, coordinates, strand),
not by the entire JSON metadata object. Retain existing successful relationships
and reject conflicting sequence hashes. A partial retry remains partial.

When the official MGnify route lacks an analysis/file relationship, an explicit
versioned ENA accession embedded in the original contig identifier can recover
the original record. Accept only that exact accession version, one unambiguous
FASTA record, the pinned full length, valid nucleotide alphabet and coordinate
bounds. ENA may redirect an accession request to a compressed historical assembly;
detect gzip by its magic bytes and enforce the externally configured download
byte limit (`mgnify_ena_max_download_bytes`). Cache that assembly for reuse. This
is identifier-based recovery; it does not establish translated protein agreement
and does not authorize substituting a similar or newer assembly.

Audit the saved state against the pinned occurrence cache:

```bash
python scripts/deepclust/providers/mgnify/audit_mgnify_occurrences.py \
  --state /data/run/nucleotide_by_db/mgnify/state.sqlite \
  --occurrences /cache/MGnify_cache/occurrences.2026_07.sqlite \
  --output /data/recovery/coverage.json \
  --aggregate-fasta /data/run/nucleotide_by_db/mgnify/full_contigs.fna
```

This checks all requested mappings, saved pipeline versions and optional exported
FASTA length/SHA256 values; missing historical version fields are counted explicitly, and reports missing/extra occurrence keys and incorrectly
completed tasks. Run against a quiescent writer for final reproducible counts.
Refresh aggregate mapping/FASTA/status exports after a standalone recovery; a
finished main worker will not refresh them automatically. Do not use a broad
reset to retry absent-in-release proteins: a representative API 404 cannot resolve
the distinction between missing occurrence metadata and missing protein sequence.

The main worker also retains prior successful links if an explicit unresolved-task
retry subsequently fails every remote request. Its exports keep those links while
reporting `partially_downloaded`; no failed retry may erase recovered occurrences.
After exhausting the MGnify transfer route, the same exact-version ENA fallback
may be tried even when the original failure was transport-related. If both fail,
the transport diagnostic remains available rather than becoming source absence.

Reuse an already cached exact-version ENA source before attempting another remote
MGnify transfer. The audit loads the requested official relations in bulk and
releases the state database read cursor before file verification. A regression
fixture checks that another SQLite writer can commit during the slow file check.
