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

## Body failures, hidden partial results and exact ENA fallback (2026-11-09)

A completed worker is not proof of complete occurrence recovery. Audit every
requested official occurrence, not only protein statuses. The old run mislabeled
23 read timeouts and three interrupted response bodies as processed-assembly
problems. Another protein had no compatible analysis. Eighteen proteins marked
`downloaded` still lacked twenty additional official occurrences.

The shared downloader now retries truncated streamed bodies, restarts their
partial files and publishes only a completed transfer. Typed transport errors
remain retryable. The resolver returns successful records together with failed
occurrence diagnostics; a task with both is `partially_downloaded`. Source ID,
full length, coordinates and pinned pipeline checks remain mandatory.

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
