# MGnify: procedure and investigation memo

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

API retrieval implemented; broad nonrepresentative coverage requires complete release metadata, still downloading at the dated checkpoint.

## Local implementation and cache

Cache: `/netmnt/vast01/cbb01/tolstoy/MGnify_cache`.

Scripts:
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/mgnify_bulk_mapping.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/retrieve_mgnify_contigs.py`

Legacy run source key: `mgnify`.

## Reusable procedure

1. Use the accession's exact release occurrence records, not only the small representative protein API. A protein-API 404 does not establish absence.
2. Download/reuse complete release metadata and scan row groups for requested MGYP IDs. Preserve all occurrences and all original hit columns.
3. Map occurrence ERZ assembly -> MGYA analysis and exact contig name. Pipeline v5 supports the contig endpoint; older analyses require the downloadable FASTA labelled `Processed contigs`.
4. Cache/decompress each assembly once and byte-index exact FASTA IDs. Retrieve the full record, never the gene coordinates.

```bash
/netmnt/vast01/cbb01/tolstoy/software/deepclust_dataretrieval/.venv/bin/python -u /home/tolstoy/LOGAN.dir/scripts/deepclust/mgnify_bulk_mapping.py --root /path/to/run/nucleotide_by_db --cache /netmnt/vast01/cbb01/tolstoy/MGnify_cache --workers 4 --retrieve --watch-network-errors
```

Create the log directory before launching under nohup. Supply `--handoff-pid` only after verifying it belongs to the older representative worker for this same run; the script also checks process identity.

## Verified investigation, failures and limits

Pinned metadata URL is the 2026_07 Parquet, 546647111537 B, 8548176522 rows, 69564 row groups. A saved footer-only planning artifact is not a complete Parquet database. The sparse partial file's apparent size is not downloaded byte count. Consult `bulk_status.json` and the committed range journal.

`metadata_download.sqlite` journals fsynced 256 MiB range hashes, source ETag/Last-Modified and exact range validation. Resume only committed ranges of the same source. `occurrences.2026_07.sqlite` and row-group checkpoints preserve mapping work. Partial scans must not report accession absence. Connection failures/HTTP 408, 429, 5xx retry with `--watch-network-errors`; integrity failures remain fatal. At 2026-11-06 10:03 EST, EBI connection timed out and the worker was retrying every 60 seconds with saved data intact.

Exports: `bulk_occurrences.tsv`, `hits_with_bulk_occurrences.tsv`, `bulk_mapping.complete.json`, source `state.sqlite`, and full contig FASTAs. API amino-acid comparison validates an accession record; it is not a sequence search or newer-assembly remapping. Bulk mappings rely on official release occurrence IDs.

Verified example: MGYP003384272422 -> ERZ1761052.200-contig-1240 -> MGYA00585507 -> complete 185531 bp contig. Initial low retrieval coverage reflected representative API coverage; it did not prove that remaining proteins lacked source contigs.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Historical combined investigation: `/home/tolstoy/LOGAN.dir/scripts/deepclust/NUCLEOTIDE_RETRIEVAL.md`.
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/mgy_proteins_metadata.parquet
- https://docs.mgnify.org/src/docs/mgnify-proteins-contig-sequences.html
- https://docs.mgnify.org/src/docs/mgnify-proteins-parquet-queries.html

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## Throughput tuning: 2026-11-06

The four-connection worker was downloading around4.88MB/s at83.997GB received;
311 fully committed256MiB ranges (83483426816bytes) were preserved through one
controlled restart. Uncommitted in-flight tails are downloaded again; do not
mistake a lower post-restart received count for loss of verified ranges.

The downloader now reads `metadata_transfer_control.json` in the permanent cache:

```json
{"workers": 8}
```

An integer from1 to32 controls the number of submitted HTTP ranges. Write changes
by atomic temporary-file replacement (or the shared write_json helper). Raising
this value starts more missing ranges in the same process; lowering it lets
existing ranges finish and stops refilling above the lower target. No restart,
source-file replacement or journal reset is needed. The thread pool starts
threads lazily; the actual active range count is limited by this control file.

At11:02 EST, eight connections measured20.58MB/s average /22.31MB/s for the recent
interval, versus4.88MB/s before tuning. The target was then increased to16 for a
full-interval comparison. Consult live bulk_status.json and saved
throughput_tuning.8_connections.json / throughput_tuning.events.jsonl for actual
measurements; do not assume16 is faster without reading the results.

Status now includes workers_configured, active_ranges,
recent_bytes_per_second, lifetime bytes_per_second, committed/received bytes and
ETA. Recent transfer rate helps distinguish a current slowdown from an old
outage included in the average. Source identity, exact byte ranges, SHA256,
fsync-before-journal, completion schema validation and automatic mapping/retrieval
handoff are unchanged. The source URL remains pinned to the same2026_07 release;
changing to a mirror is not permitted to silently bypass the identity check.

Three tests pass in the isolated environment: ranged resume/source-version
rejection; exact multi-occurrence mapping with all original hit columns; and
changing1->3->1 active connection targets during a real local HTTP transfer while
producing a byte-identical final Parquet. `bulk_worker.launch.json` records the
current PID/command. Logs append to bulk_worker.log. Baseline and tuning receipts
are retained beside the download journal. Use these files for status instead of
sparse file apparent size or an obsolete PID.


Sixteen-connection observation at2026-11-06T11:04:26.944165-05:00: 87.48GB received (16.00%), recent rate17.16MB/s and average20.81MB/s. Target16 was retained; active range count was16. The service returned consistent ETag/Last-Modified and ranges continued to commit. Full measurement is in throughput_tuning.16_connections.json. Metadata download remains incomplete; the estimated remaining transfer time is approximately6.1hours at the measured average, subject to network variability.


## Explicit parameters and external settings (2026-11-06)

Job inputs, run/protein IDs, cache/output paths, token-file paths and machine-specific
executable paths are now explicit CLI arguments. Earlier bare commands in dated
investigation notes describe the older interface; supply the required arguments
shown by --help. Do not reintroduce a personal run or accession as a script default.

All44 original Python modules/entrypoints in scripts/deepclust were audited.
Generic runtime defaults now live in `runtime_defaults.json`; pinned provider URLs,
release IDs, checksums and expected sizes/counts live in `source_releases.json`.
Both are beside the scripts. CLI options override runtime defaults; --defaults-file
and --sources-file accept external overrides. Job-specific inputs remain required
and are not silently selected from these bundled generic files. Launchers propagate
configuration-file overrides to child workers.

Current explicit job parameters and30 complete example invocations are in
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`/home/tolstoy/LOGAN.dir/scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; LOGAN presence needs --catalogue; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


## Complete occurrence mapping and four-way retrieval (2026-11-06)

The546,647,111,537-byte2026_07Parquet finished downloading19:26EST. All69,564row
groups were scanned; bulk_mapping.complete.json reports41,343/49,225requested
proteins found and7,882absent from this completed release. The scan finished around
20:17; final exports completed20:22. Occurrences SQLite has56,306rows:17,558from
pipeline4.1 (5,579distinct assemblies) and38,748from5.0 (8,167assemblies). These
are occurrence/assembly counts, not downloaded-protein counts.

Version is explicit in Parquet pipeline_version and analysis attributes.pipeline-version.
Normalize4.099999904632568as4.1; select matching analysis versions, not arbitrary
newer analyses. ERZ773202 has MGYA00580998=5.0 and MGYA00511079=4.1. The current
implemented4.1route caches the complete processed assembly and byte index;5.0uses
an exact full-contig endpoint. A metagenome assembly is not necessarily one genome.
First-time4.1acquisition is expensive; reuse after indexing is local and fast.

The serial worker was replaced under nohup at about20:50EST by --mgnify-workers4.
parallel_retrieval_handoff_20261106.json preserves the old parent/child, baseline
1,064proteins /1,142contigs and the new command/PID. Current worker launch lives in
the run's mgnify/worker.launch.json; the old bulk parent was stopped after its
completed metadata/mapping work. bulk_status.json now identifies the new retrieval
worker. Do not report the obsolete parent as the current live worker.

Each retrieval thread has its own reusable HTTP session. Completed records return
to the main thread for SQLite updates. Whole-assembly download, decompression and
index locks avoid duplicate/racing cache construction. Concurrency and shared
index reuse have two focused tests; the three bulk mapping/resume tests still pass.
Job paths and workers are CLI parameters; generic defaults remain external JSON.

The20:57version audit found475proteins/510contigs through4.1 and630/656through5.0;
18proteins overlapped, giving1,087unique proteins. Use actual selected analysis
versions from cached assembly-analysis JSON; old receipts without analysis_accession
can recover that ID from the exact source_url, never infer a version from ID numbers.
A later consistency audit found zero occurrence-versus-selected-analysis mismatches.
Counts evolve; retrieval_by_pipeline_20261106.json is a dated snapshot.

Network latency is significant even for tiny records. A diagnostic5.0contig GET
returned2,336bytes but took15.936s to headers; a4.1assembly-file request timed out
at40.322s. network_latency_probe_20261106.json holds the bounded sample. These are
samples, not average throughput. legacy_assembly_cache_audit_20261106.json found no
orphaned processed assemblies in the old run cache; completed assemblies/indexes
are being reused in MGnify_cache. Do not claim cache relocation caused duplication.


2026-11-07 recovery: the four-worker MGnify process stopped at09:57 on an
SQLite commit with database-is-locked, leaving23952downloaded proteins.
No process held the state DB at investigation time. Runner state connection
now uses external nucleotide_common.py/state_sqlite_timeout_seconds=120
(previous Python implicit5seconds). Restarted pending tasks only, without
--retry-unresolved, preserving successful and classified-missing rows.
Two parallel retrieval tests pass; live counts advanced after restart.
Launch receipt mgnify/worker.resume_20261107.json, log worker.log.
Do not report a live worker merely from unchanged counts; verify its PID/log.


## Eight-request error investigation/recovery (2026-11-07 14:26EST)

The eight historical error tasks had RuntimeError('HTTP retry limit: URL'):
six individual contig GETs and two assembly-analysis listings. This message
only arose after exhausting the client's three-attempt retry path. Original
HTTP codes were discarded; the possible retry-path responses were429/500/502/
503/504. Do not claim a particular historical status or confirmed rate limiting.
All eight exact URLs returnedHTTP200 when probed, in0.67–3.49seconds. There was
no evidence of permanent missing records. Failed protein IDs are in the audit
snapshot and data/project-evidence.json (records.mgnify_error_recovery and tables.mgnify_recovered_links).

All8proteins recovered at14:26:31, yielding10full contigs (8records through5.0,
2through4.1). MGYP003421521842 has3official occurrences; others have1each.
The full lengths,SHA256,protein occurrence bounds and selected analysis pipeline
versions were independently validated. All8live tasks now downloaded, errorcount0.
No pending/downloaded/absent-in-release rows were reset. Mainworker2296279
continued running throughout; shared caches and host pacing were reused.

Audit root: nucleotide_by_db/mgnify/error_investigation_20261107/.
initial_errors.json captures the original8tasks (including old error detail).
live_probe.json captures currentHTTPstatuses;retry/summary.json and results.json
hold retrievals and the safe merge outcome. retry/recovered_contigs.fna contains
all10records immediately; main aggregate full_contigs.fna is refreshed when its
normal worker finishes exporting. recovered_proteins.tsv and validation.json
record all IDs and checks. Do not report a source download solely from a lower
error count: all8were actually recovered and stored here.

Root cause of being left unretried: Runner takes the pending list once at startup,
and errors from that run are not requeued. Each failed request had already tried
three times. Additionally, exhausted transient HTTP responses raised RuntimeError,
which resolve_mgnify did not catch, aborting other official occurrences. Canonical
Client now raises requests.HTTPError preserving finalstatus+URL, tries remaining
occurrences, and retains a requesterror if all alternatives fail transiently.
It does not relabel transient request errors as unavailable processed assemblies.
HTTP attempts/timeouts/pacing/backoff/status codes now live in external defaults.

New retry_mgnify_errors.py captures/retries only status=error. Explicit --snapshot,
--root,--mgnify-cache,--output,--workers; --capture-errors refuses to overwrite a
snapshot; --apply is required for live state updates. Short BEGIN IMMEDIATE
transactions compare originalstatus/AA/error/links before updating; unique temp
FASTA names avoid collisions with the active main writer, hashes detect conflicts,
and partial links are preserved. Changed tasks are skipped. Failures retain their
old state and audit details. An exclusive recovery lock prevents duplicate runs.
Do not use broad --retry-unresolved for this recovery: it resets classified misses.

Future source:canonical checkout scripts/deepclust/. Active Python workers retain
loaded code; the original deployment files were preserved. Future launches should
use the canonical updated code. This investigation did not restart the main worker
or install an unrequested periodic retry daemon. See references/error-recovery.md
for a reusable command.125tests cover the final code, including catchable terminal
HTTPstatus, alternate occurrence fallback, all-occurrence transient failure,
selective capture/no-apply mode,CAS merges and nucleotide-conflict rollback.

### 2026-11-09: prevent false completion and misclassified network failures

Read `error-recovery.md` before retries. The original finished run had 27 failures
(23 timeouts, three truncated downloads, one assembly with no analyses), plus
20 missing official occurrences on 18 proteins labeled downloaded. Coverage must
be audited at occurrence level, not inferred from protein totals. The canonical
scripts now retry streamed bodies, preserve partial outcomes, capture explicit
historical task subsets, merge by official occurrence keys, and support exact
versioned ENA fallback. Regression fixtures cover these cases. All job-specific
paths and recovery receipts remain in the live search directory; consolidated
verified results belong in `data/project-evidence.json` and the canonical PDF.


### 2026-11-09: verified recovery outcome

All 27 previously unresolved proteins and 20 additional occurrences on 18
previously completed proteins recovered. Current totals: 41,343 proteins,
53,374 full contigs, 56,306 official occurrence keys; zero missing or extra keys
against the pinned subset. The 7,882 release-metadata misses remain separate.
Two full original contigs were obtained through exact versioned ENA accessions
(UAFU01000450.1 and ORVT01005226.1), never by similarity substitution. The audit
also exposes 1,141 historical links without a saved pipeline-version field;
do not claim that provenance was captured for them. See consolidated evidence
and canonical report for validation scope and input/output fingerprints.

### 2026-11-09: investigation of 7,882 occurrence-release misses

All 7,882 also fail exact ID membership in the 2026_07 all-protein sequence
Parquet, while ten known-present controls succeed. This is an all-target
selected-column scan, not an inference from representative-API 404 responses.
It read 10,817 candidate groups and 5,327,013,301 compressed ID-column bytes
(including controls) in about 344 seconds. The full 1.1 TB sequence file was not
downloaded. The Parquet ID statistics are unsorted/overlapping; select every
candidate group, never only the first min/max match. Cache provenance and per-group
SHA256 checks make the scan resumable. `probe_parquet_ids.py` implements the check.

Official 2022_05 README acknowledges proteins published without FL, biome or ERZ
metadata. This is a documented possible historical cause, not proof that all
7,882 have that cause. A 32 MiB prefix of 2022 sequence metadata contains 536,841
complete rows, IDs 1..1,237,402, and no missing-input matches. This is only a prefix
observation. The historical 2019_05 MGYP-to-ERZ table is 4,328,717,327 bytes,
MD5 ea857dce8834b95b3abdfe00a157bbe7. Cache it and scan exact original identifiers
before concluding that an accession has no historical assembly relationship.

Reusable source-controlled tools: `probe_parquet_ids.py`, `cache_http_ranges.py`,
`probe_mgnify_legacy.py`, and `src/deepclust/scan_gzip_mgyp_ids.cpp`.
Configs/examples define release, URLs, transfer limits, retries and concurrency;
pass input/cache/output/executable paths explicitly. Live investigation receipts:
`nucleotide_by_db/mgnify/metadata_misses_20261109/` and the persistent
`MGnify_cache/membership_2026_07/`. No source-resolver state is reset by these probes.


### 2026-11-09: complete historical assembly-link scan

The entire verified 2019_05 assembly table (1,106,951,200 rows) yields 2,176
missing-input proteins and 2,444 distinct MGYP/ERZ relationships across 1,467
assemblies. The remaining 5,706 inputs are absent from that table. The native
scan completed in 194.845 seconds; one independent positive-control protein is
excluded from these counts. All source fields and parent multiplicity survive.

Important schema difference: 2019 assembly lists use commas, not the semicolons
used in the 2022 release description. `assembly_separator` is explicit per file
in configuration. `normalize_assemblies` validates each ERZ and preserves every
parent and raw source row; a fixture rejects using the wrong delimiter. Do not
carry a newer release's schema backward without inspecting the original fields.

MGYP000025871056 has source assembly ERZ650754 in 2019 and a bare-header exact
452-aa sequence in the official 2022 FASTA prefix. A full original contig has
not yet been identified for it. Positive cached listing/index checks found 942
processed assemblies, parents for 1,271 of the recovered 2,176 inputs. Cached
absence is not a live/global availability result. The next mapping asset is the
2019 gene-header dump; this investigation has not downloaded/indexed those four
large header files and has not inflated the production nucleotide counts.

Per-accession classification: live `metadata_misses_20261109/accession_classification.tsv`.
Raw exact matches and normalized one-parent-per-row exports: `legacy_2019/`.
Consolidated evidence, checksums, controls and source-reason limits are in
`data/project-evidence.json` under `mgnify_metadata_miss_investigation_20261109`.
Current-accession absence is established; formal suppression/merging reasons for
all missing IDs are not established. Do not substitute a representative or a
similar protein's parent.


### Translation policy clarified (2026-11-09)

Retrieve complete source contigs through authoritative identifiers and coordinates.
Do not translate or compare amino-acid sequences unless the user explicitly requests
that validation. The historical recovery preview used code 11 as an unverified
assumption; it was not established for each source. That preview did not update
production state. `recover_mgnify_legacy_cached.py` now skips translation entirely
unless explicitly invoked with `--validate-translation`; only that opt-in reads
`policy.genetic_code`. No sequence column or genetic-code setting is required for
ordinary identifier-based recovery. Full contigs remain intact. Do not use a
translation mismatch to reject an authoritative mapping in ordinary retrieval.


### Historical header indexing and cached full-parent recovery

`index_mgnify_legacy_headers.py` ingests exact-ID scan matches only after the
complete archive receipt, requested-ID fingerprint, source identity, byte count
and matched-row count agree. Pass `--scan-complete`, `--matches`, `--ids`,
`--archive-complete` and `--cache` explicitly. The shared SQLite index retains
original headers, multiple parents, duplicate observations, parse failures and
per-accession source coverage. New accession batches reuse the downloaded archive
but require an additional exact-ID scan; selected-ID coverage is not a global index.

`index_mgnify_cached_assemblies.py` inventories existing processed FASTA and
byte-offset indexes using cached transfer receipts. Pass `--cache`, one or more
`--metadata-cache` directories, `--workers` and `--output`. This is an inventory
of existing files, not a new checksum validation of every cached assembly.

`recover_mgnify_legacy_cached.py` accepts explicit `--config`, `--proteins`,
`--index-cache`, `--assembly-manifest` and `--output`. Configuration provides
`release`, the source list with archive names/MD5s, and `policy.alias_delimiters`.
The input TSV requires `protein_id`; `sequence` is needed only for explicitly
requested translation validation. The script exports entire source FASTA records
using exact contig identifiers or a unique identifier prefix followed by a
configured delimiter. It rejects ambiguous aliases and out-of-bounds coordinates;
it never guesses the contig from a sequence ordinal or searches for a similar
protein. The isolated output includes mappings, full FASTA and diagnostics and
does not modify production retrieval state. Missing aliases remain unresolved.

Parallel range downloads no longer initialize a shared project JSON mirror.
Project-cache metadata updates and their JSON mirrors are serialized with a
per-project file lock to prevent concurrent startup failures. Fixture tests cover
the race, source coverage, ambiguous identifiers, complete-contig extraction and
the rule that ordinary recovery never calls the translation function.
