# Persistent caches, authentication and recovery

IMG protein mappings can be repopulated from the [installed JGI metadata Parquet](img-local-metadata.md). Keep this provider snapshot separate from the verified mapping cache and full-scaffold sequence cache. An unresolved metadata lookup can use the configured IMG/MER fallback.

## Cached nucleotide FASTA

Store sequence files in BGZF. Plain FASTA is a run output. Keep protein-to-contig
mappings, source IDs, coordinates and provider checksums when evicting sequence
objects. Reuse the compressed file directly through its index. Cache relocation
uses real paths recorded in the catalogue. HTSlib supplies `bgzip`.

| Source | How sequence access works after eviction |
|---|---|
| IMG | Use the original scaffold export or authorized project-file download. Project FASTAs use BGZF and a GZI block index. Selected scaffolds use individually compressed BGZF records. |
| MGV | Run `mgv_cache.py prepare --cache "$MGV_CACHE"` before cache-only extraction. The protein and contig metadata remain available. |
| TOPAZ | Supply the assembly FASTA path. For a missing OSF assembly in the provider's `assemblies/` directory, the retriever uses the saved inventory, verifies the source size and SHA-256, and writes BGZF. |
| MGnify | Processed assemblies and individual contig responses use BGZF. Protein-to-scaffold and length lookups use the metadata database independently. |
| NCBI | Retrieve the nucleotide by accession directly. Results are written to the requested output. |



For the JGI Globus route, see [authorization, staging, transfer monitoring and
cache import](globus-jgi.md). A transfer task and a completed cache index are
separate receipts.

## Configured paths and execution records

Documentation uses uppercase path symbols such as `${REPOSITORY}`, `${IMG_CACHE}`
and `${SEARCH_OUTPUT}`. Supply actual absolute paths through the command line or
external configuration. Shell examples expand these symbols only after the
operator assigns them; the names are not hidden script defaults. Run relative
script paths from the configured repository checkout.

| Path role | Meaning |
|---|---|
| `REPOSITORY`, `TOOLS_BIN`, `UPSTREAM_RETRIEVAL`, `SAUTE_ROOT` | Configured source checkout and tool installations |
| `DATA_ROOT`, `SHARED_ROOT`, `SEQUENCE_DATA` | Shared storage and the selected database installation |
| Provider-specific `*_CACHE` | Permanent stores reused across searches; preserve their documented internal layout |
| `SEARCH_OUTPUT` and other `*_OUTPUT` symbols | A chosen experiment/export directory, separate from reusable source caches |
| `SORT_SCRATCH`, `INPUT_DIR`, `LOGAN_CATALOGUE` | Explicit working space, supplied inputs and catalogue location |

Deployment values and earlier experiment locators are retained in
`data/project-evidence.json` under `Documentation_deployment_context` and the
applicable experiment record. A recorded historical path is provenance, not a
current default. Credentials remain outside Git.

Keep scheduler IDs, PIDs, personal collection UUIDs, exact launch times and live
progress in run manifests/status/receipts and consolidated evidence. Procedures
explain how to find and validate those records. Scientific accessions, release
identifiers, checksums, approved parameters and completed results retain their
explicit source/snapshot scope.

## IMG project cache

The cache root is an explicit input. Its layout is:

```text
cache.sqlite                      project aliases, source files, full-contig byte locations
protein_contig_mappings.sqlite     requested-protein relationships, independent of jobs
scaffolds/sequences.sqlite         shared full-scaffold sequence index
scaffolds/objects/<sha256>         BGZF records keyed by decoded FASTA checksum
restoration_queue.sqlite          durable file/request states
objects/<sha256>.bgz              verified project nucleotide BGZF; .gzi gives logical offsets
project_files in cache.sqlite     project membership and exact file version
partial/                          resumable source/ZIP transfers
locks/                            source-object and retrieval locks
catalogue/                        official inventory and audit receipts
metadata/                         general searchable IMG/GOLD snapshots
credentials/                      private local credentials; never in Git
```

Keep project identifiers, mappings and full-contig locations through sequence eviction. The current batch mapper stores only requested-protein relationships;
it does not build a project-wide gene index. Its mapping cache is separate from
the shared nucleotide-object index. See the [current IMG procedure](img-scaffold-retrieval.md).
Restoration and transfer are distinct steps. `RESTORED`/`READY` indicates provider
availability; cache publication requires source size and MD5 verification plus
a local SHA-256. Successful HTTP 200 HTML is not a sequence download.

`manage_img_restoration.py` durably registers/polls exact files. It reconciles
existing requests before submitting, reloads the token, alternates eligible
retries with new files, and backs off after repeated transient failures.
Direct download failures can fall back to JGI's official grouped ZIP endpoint.
Only the exact expected member is copied; source hashes are verified afterward.
Dynamic incomplete ZIP downloads restart; verified source objects are reused.

Retain provider inventories, accepted restoration requests,
full-contig exports and contig byte locations. Cache acquisition and retrieval
of a requested protein's parent are distinct operations. The downstream search
is TBLASTN against full nucleotide contigs.

The original IMG queue was selected from 156 direct IMG BLAST subjects covering
113 project labels. It resolved 98 projects; 15 labels remained unresolved.
Cluster expansion introduced 6,447 project labels. A completed original queue
does not mean all expanded-hit projects have been acquired. Ranked batches
extend coverage explicitly and retain their selection/size/status receipts.

## Authentication

Data Portal bearer tokens and IMG browser sessions are separate. Metadata
inventories can be public, while downloads require a valid JGI token. Normal
IMG catalogue exports use an explicit browser cookie jar. Do not commit either.

`jgi_token_refresh.py` uses the standard JGI OAuth refresh-token grant with a
private OAuth JSON file for both state and downloads, or separate state and token files. It imports a new login response
only when explicitly requested, rotates private files atomically, renews before
the earlier access/refresh expiry, and preserves manual token replacements.
Access tokens alone cannot renew sessions. Device authorization and token
exchange were rejected for the portal's public client. Provider session ceilings
can still require another login; indefinite unattended login is not established.

Use mode 0600 for credential files. Never put token contents, login responses,
browser cookies or database passwords into commands, reports or Git commits.

## MGnify and LOGAN

MGnify's persistent cache separates release metadata, occurrence indexes,
assemblies and exact-contig indexes. Metadata transfers use committed range
receipts, source identity and hashes. Reuse a complete metadata scan for new
requests where the source release matches. Pipeline 4.1 downloads a processed
assembly once; pipeline 5 can retrieve individual contigs. Multiple workers
share assembly download/decompression locks and one task-state writer.

The MGnify example worker once stopped with a SQLite lock error. Its configured
state connection now waits up to 120 seconds. Resuming pending tasks without
`--retry-unresolved` preserves already classified missing records and successes.
Check PIDs and logs; unchanged counters alone do not establish worker liveness.

For LOGAN, retain the validated BLAST database and provenance, reuse it, and
extract full contigs with `blastdbcmd`. Do not retain owned temporary compressed
inputs or full decompressed FASTA after successful construction/validation.

## Integrity and resume

Keep source release IDs, inventory receipts, counts, file hashes, exact commands,
and elapsed times. A completed source index must reference the expected complete
source object, rather than an older selected-contig subset. Partial retrieval
retains successful links and explicit failure reasons. Never classify a timeout,
authentication error, missing deployment route or parse failure as biological
absence. See each source memo for tested recovery commands and known failures.


## Source checkout deployment

Use the configured source-controlled checkout for new jobs. Preserve active workers' frozen source until completion. Source/data cache paths remain explicit, so moving code does not relocate or duplicate downloaded databases.


## AGNOSTOS and HMP candidate searches

The complete selected AGNOSTOS release has been inspected; retained source
mappings/contextual metadata do not include original HMP/OSD/Malaspina nucleotide
assemblies. Reuse catalogue inventories and per-file retention receipts before
fetching another release. `cache_release_files.py` and `inspect_release_cache.py`
use explicit job and retention-policy JSON files; unknown components retain their
source for review. They remove only explicitly owned release assets after safe
publication of retained components.

For authorized HMP similarity searches, `assembly_tblastn.py` and
`assembly_tblastn_batch.py` stream source decompression into makeblastdb, validate
with blastdbcheck, retain BLAST databases/provenance, and extract full matching
records with blastdbcmd. Configure every input, sample, URL, checksum, executable,
cache/output path and search parameter externally. Remove only named compressed
sources explicitly authorized for cleanup after validation. No whole decompressed
assembly FASTA is retained. Candidate results do not update official parent
mappings automatically. See the AGNOSTOS memo for ENA SRS lookup and service limits.
