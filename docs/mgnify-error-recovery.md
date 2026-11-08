# Recover selected MGnify request errors

`retry_mgnify_errors.py` retries a fixed snapshot of `status='error'` tasks while
the main retrieval worker continues. It reuses the same HTTP and assembly caches,
shared host pacing and exact occurrence metadata. It does not reset `pending`,
`downloaded`, absent-in-release, or assembly-mapping classifications.

For a new recovery batch:

```bash
python scripts/deepclust/retry_mgnify_errors.py \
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

The historical client discarded HTTP status after three retryable responses,
raising a generic `RuntimeError('HTTP retry limit: URL')`. This also bypassed
MGnify's exception handlers for trying other official occurrences. The client
now raises a catchable HTTP error containing the final status and URL. MGnify
tries its remaining official occurrences; if none succeed and a temporary HTTP
or connection failure remains, that failure is retained as a request error,
rather than classified as unavailable assembly data.

The main worker takes its pending-task list at startup. It does not periodically
requeue failures from the same run. Use the targeted command above; avoid
`--retry-unresolved` for this purpose because it also resets non-error unresolved
classifications. Running Python workers retain their already loaded code; updated
code takes effect in new workers. Preserve an active worker's deployment files
and use the canonical checkout for future launches.

## Validated recovery on 2026-11-07

All eight historical failures recovered, producing ten full contigs. Six failed
URLs were individual-contig endpoints; two were assembly-analysis listings. All
eight URLs returned HTTP200 when rechecked. The historical exact status codes
were not logged, so the distinction between rate limiting and a specific 5xx
response cannot be reconstructed. No evidence of permanent source absence was
found. The main four-worker download was not interrupted.

Validation checks the recovered FASTA lengths/SHA256, occurrence-coordinate
bounds, and the selected analysis pipeline version against the pinned occurrence
metadata. Details: `data/project-evidence.json (records.mgnify_error_recovery and tables.mgnify_recovered_links)`.
