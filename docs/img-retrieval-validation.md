---
title: "DeepClust: tests and validation"
author: "DeepClust retrieval project"
date: "15 November 2026"
---

# Scope and outcome

This document describes IMG retrieval, metadata-only batch mapping, the compact MGnify index, and checkpoint-aware HMM reporting tests. Each section distinguishes synthetic fixtures from live validation and explains what passing establishes. The opening sections describe IMG taxon discovery; later sections cover the subsequent additions. HMM reporting tests verify file selection and counting, not the scientific accuracy of model assignments.

**All 110 IMG regression tests passed.** A live run starting with an absent test mapping database discovered the correct taxon, mapped the protein to its original scaffold, and exported its full 1,787-nucleotide sequence. Repeating the run used the caches, made zero IMG requests, and produced identical output hashes.

The IMG taxon-discovery implementation tested in the opening sections is commit `aaa07af6e801`. The canonical evidence record is `IMG_taxon_discovery_validation_20261114` in `data/project-evidence.json`. It contains every test name, test/source fingerprints, live configuration fingerprint, completion receipts, request-log fingerprints and output checksums. The PDF summarizes those records; it is not a second independent statistics store.

# What changed and why

The existing expanded-table mapper requires an exact native protein ID and a numeric IMG taxon ID. The prior all-input driver could resolve taxa only from saved relationships and local project catalogues. A legacy protein absent from those catalogues could therefore stop before a useful remote search.

The driver now checks the authenticated IMG connection, searches the native protein ID using IMG's Gene ID search, validates the returned identifiers and links, caches the verified taxon and annotations, and then calls the existing scaffold mapper. It does not infer a scaffold by truncating the protein name, compare protein sequences, or choose a taxon from several alternatives.

Debugging also exposed a misleading response: an empty taxon parameter caused IMG to return a database software error inside an HTTP-200 page. The client now prevents that invalid metagenome-detail request and reports embedded server errors separately from missing genes. HTTP 200 alone is not accepted as authentication or a valid mapping.

# Targeted checks for the new behavior

| Check | What is exercised | Required result |
|---|---|---|
| Authenticated connection | Read the configured IMG page before discovery; detect sign-in content and require its authenticated logout link | An invalid session stops before the Gene ID search and does not create a negative mapping |
| Exact Gene ID search | Submit the official form fields and read the complete paginated JSON table | Returned native ID and displayed gene link match the requested protein exactly |
| Taxon and assembly identity | Compare the composite Gene ID with the taxon and data type in its link | Conflicting taxon, nonmatching identity, or a link outside IMG is rejected |
| Numeric isolate ID | Resolve its taxon from the official genome link | A unique same-origin numeric taxon is required; a foreign link cannot replace it |
| Missing versus ambiguous | Exercise zero matches and two verified taxa | Preserve distinct outcomes; do not invent a mapping or choose the first taxon |
| Durable metadata | Save taxon, native ID, genome description, protein name and source evidence before scaffold retrieval | Information survives a later mapping/download failure and can be reused |
| Old missing-taxon failure | Start with a saved local-catalogue failure, then discover the taxon | The prior failure does not suppress the newly possible mapping |
| Taxon-cache reuse | Remove only the parent relationship in a temporary fixture while retaining its taxon observation | Mapping can proceed without another taxon search |
| Full cache reuse | Repeat a completed request with its mapping and DNA cached | No discovery, mapping or download request; output remains identical |
| Invalid detail request | Supply an empty, unknown or nonnumeric taxon | Fail before sending the request |
| Embedded server failure | Supply an HTTP-200 body containing IMG's software-error response | Report a server application failure; do not report protein/scaffold absence or expose backend details |

Fixtures are local synthetic data and mocked HTTP responses unless explicitly described otherwise. They check program behavior, not current availability of all IMG records. The timeout regression includes a deliberately stalled local HTTP process; it is not a stalled JGI download.

# Live provider test

The live test used native protein `SL_5KL_010_BRINEDRAFT_100359702`, whose DeepClust accession is `Environmental_JGI_Aquatic_SL_5KL_010_BRINEDRAFT_100359702`.

IMG's Gene ID search identified taxon **3300000350**, annotated the protein as **Site-specific recombinase XerD**, and described the source as alkaline brine water microbial communities from Lake Bitter, Kulunda Steppe, Russia, sample 5KL_010_BRINE. The normal expanded-table mapper then returned scaffold **SL_5KL_010_BRINEDRAFT_10035970**, length **1,787 nt**.

The original direct export of this scaffold was checked for its requested identity, allowed nucleotide symbols and full expected length, then saved in the common sequence cache. The automated test reused that verified sequence. Thus the live automated run tested discovery and mapping against IMG; it did not claim a fresh sequence download on every run.

The final implementation was exercised with a new, empty test mapping database and an input containing only the DeepClust protein ID. The configured production project catalogue and sequence cache were read without deleting their contents. The driver discovered the taxon, mapped the scaffold and exported the FASTA. A second invocation used the same configuration and completed from cache.

| Observation | Result |
|---|---|
| Requested proteins / recovered proteins | 1 / 1 |
| Unresolved proteins | 0 |
| Full original scaffolds | 1 |
| Scaffold length | 1,787 nt |
| Initial automated run | 9.15 seconds |
| Cached repeat | 1.90 seconds |
| Requests during the cached repeat | 0 |
| Output checksums across both runs | Identical |

The timings describe this one small test; they are not a throughput estimate for a full database. Zero requests was checked by comparing request-log fingerprints before and after the repeat. Fixture tests also fail explicitly if the cached path invokes discovery or mapping.

Validated taxon and protein-name observations were copied into the permanent common mapping cache. The verified protein-to-scaffold relationship and full scaffold sequence are also in the permanent caches. Temporary test caches are validation artifacts, not the sole copy of provider information.

# Sequence integrity and validation limits

FASTA checks apply to the stored file, not a sequence reproduced in prose. The full FASTA output is byte-identical to the shared cached object.

Sequence SHA-256 (letters only):

```text
7ac3af88b79c1b20651921f7cc6497e9a1593a118c04b2b478a1df6d619f2c9a
```

FASTA SHA-256 (header, wrapping and newlines included):

```text
8881599d65aed3692570c6ad28a0e911aecccef5a6266565f67cfa544e3cf5d9
```

This establishes identifier-based provenance, full-record length and local integrity. It does not establish a translated match to the amino-acid sequence. Translation was neither requested nor performed. One successful live legacy accession does not demonstrate recovery of every legacy accession or all possible taxon ambiguities. Numeric-ID and failure cases have fixture coverage; this update did not test every such case live.

The regression suite includes historical project-file and restoration components to ensure compatibility. Passing their local fixtures does not mean this validation downloaded assemblies, submitted tape-restoration requests, changed browser carts or established current provider staging capacity.

# Reproducing the checks

Use the repository environment, which contains the dependencies required by the IMG/VR fixtures:

```bash
.venv/bin/python -m unittest discover -s tests -p 'test_img*.py'
```

An earlier invocation with the system Python could not import two IMG/VR modules because PyArrow was absent. The complete suite was rerun in the repository environment and passed. That environment error was not a failed biological or mapping assertion.

For an authorized live test, supply the normal driver with explicit protein input, shared cache paths, output directory, source settings and a private browser cookie jar:

```bash
.venv/bin/python scripts/deepclust/providers/img/retrieve_img_batch.py \
  --config /absolute/path/validation-config.json
```

The configuration and receipts for the completed live test are located by the canonical evidence record. To repeat the empty-cache test, use a new small test mapping database; do not remove production cache entries. To check reuse, repeat the same configuration and compare request logs and output checksums. Keep browser credentials out of Git and reports.

# Full automated test inventory

The following inventory lists every executed test, grouped by the component under test. Descriptions are readable forms of the test names. Exact method names, source paths and source checksums are preserved in the evidence record. Parameterized subcases are included within their parent test and are not counted as additional tests.

## Acquisition policy

Source: [test_img_acquisition_policy.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_acquisition_policy.py).

- Full remote project files blocked before network.
- Existing cached project data reused without network.
- Old restoration command is blocked before queue or token access.

## Expanded-table mapping

Source: [test_img_batch_mapping.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_batch_mapping.py).

- Three concurrent batches retain successes when another fails.
- Rejects wrong identity length and link.
- Paginated batch then reuse without HTTP.
- Missing inputs skipped and valid returned mapping retained.

## Complete batch retrieval

Source: [test_img_batch_retrieval.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_batch_retrieval.py).

- Both caches failures duplicates and every input accounted for.
- Import requires whole record and exact digest and handles new input sets.

## Project-cache contigs

Source: [test_img_cached_contigs.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_cached_contigs.py).

- Full contig dedup and all blast columns preserved.
- Native numeric gene with project and readonly.
- Multiple immutable versions are retained and can be pinned.
- Parallel project metadata writers keep JSON and database consistent.

## Common sequence cache

Source: [test_img_contig_cache.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_contig_cache.py).

- Three exports use independent sessions and limited run resumes.
- Download publishes shared objects before next export and resumes.
- Cross job reuse and idempotent publication.
- Corruption length and conflicting versions are not silently reused.

## Direct scaffold exports

Source: [test_img_direct_download.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_direct_download.py).

- Direct request rejects more than ten before HTTP.
- Progress stream cannot extend total request deadline.
- Direct mapped download does not read or mutate cart.

## Export deadlines

Source: [test_img_export_deadline.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_export_deadline.py).

- Timeout is retried and validated before acceptance.
- Actual stalled HTTP process is terminated by deadline.

## Compatible source-file selection

Source: [test_img_file_selection.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_file_selection.py).

- Archived complete annotation beats ready rna track.
- Matching annotated fna beats ready raw contigs.
- No compatible pair rejects raw FASTA and rna tracks.
- Bad source pairs cannot publish complete index.
- Legacy false complete index is not reused.
- Cached repair preserves hits and keeps archived project unresolved.

## Download batching and resume

Source: [test_img_mapped_downloads.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_mapped_downloads.py).

- 5000 batch bound and resume preserve verified results.

## Permanent mapping and annotation cache

Source: [test_img_mapping_cache.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_mapping_cache.py).

- Names persist with history without changing parent mapping.
- Persists aliases and one to many without an HTTP request.
- Success is durable when another request in window fails.
- Import retains versioned rows without asserting complete response.

## Explicit missing-FASTA responses

Source: [test_img_missing_fasta.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_missing_fasta.py).

- Only exact scaffold message is skipped.
- Common report keeps the latest observation across resume.
- Sidecar is required to account for missing DNA.
- Direct resume preserves positive DNA and missing report.
- Isolated worker preserves partial valid response.

## Parallel mapping

Source: [test_img_parallel_mapping.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_parallel_mapping.py).

- Error stops mapper without retry.
- Mapping sessions are independent and concurrency is bounded.

## Project-list comparison

Source: [test_img_project_comparison.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_project_comparison.py).

- Exact sets and unresolved identifier accounting.

## Source-project scaffold recovery

Source: [test_img_project_scaffold_recovery.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_project_scaffold_recovery.py).

- Exact original or canonical ID preserves complete records and offsets.
- Duplicate or partial matching source record is rejected.
- Verified scaffold alias is permanent and conflicts stop before reuse.
- Resume rejects changed configuration without overwriting request.

## Protein-name retrieval

Source: [test_img_protein_names.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_protein_names.py).

- Offline import fingerprint and idempotence.
- Backfill reuses names preserves parents and resumes.
- Numeric gene missing taxon is reported without guessing.
- Parallel batches checkpoint success even when peer fails.

## Request retries

Source: [test_img_request_retry.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_request_retry.py).

- Delayed recovery and sanitized retry event.
- Retry limit and no authentication retry.
- Mutation is not blindly reposted but export is retryable.

## Requested-record extraction

Source: [test_img_requested_contigs.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_requested_contigs.py).

- Exact requested IDS and full contig preserve duplicate input rows.
- Requested sequence duplicate IDS rejected.
- Only exact native attribute matches.
- Gzip sources with checksum names.
- Official scaffolds use taxon without annotation and keep missing occurrences.

## Mapping checkpoint/replay

Source: [test_img_requested_mapping.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_requested_mapping.py).

- Unmapped report survives replay without duplicate rows.
- Interrupted window replayed and input changes rejected.

## Restoration-capacity checks

Source: [test_img_restoration_capacity.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_restoration_capacity.py).

- Zero staging space blocks post without recording uncertain submission.
- Accepted request is polled without requiring new staging space.
- Locally cached file does not require restoration.
- Missing capacity is not reported as disk full.
- Sufficient staging but exhausted personal quota is distinct.
- Sufficient capacity passes.

## Restoration/download workers

Source: [test_img_restoration_download.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_restoration_download.py).

- New failure is retried during ready queue with fairness.
- Retry cooldown and deadline respected.
- Pair uses compatible queued versions instead of arbitrary cache roles.
- Http500 is retried and bundle prepared after success.

## Full-scaffold retrieval and response validation

Source: [test_img_scaffold_retrieval.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_scaffold_retrieval.py).

- HTTP to full contig cache preserves duplicates and sequence then offline reuse.
- All one to many scaffolds preserved.
- Short CDS is rejected and not cached as full scaffold.
- Authentication failure stops network batch and prepares workspace file.
- Official GFF and full FASTA export imports without network.
- GFF CDS end is not assumed to be full scaffold length.
- Normalized mapping requires all scaffolds before cache publication.
- GOLD and cached alias conflict does not select a new assembly.
- Existing project cache reused without new download.
- Cache integrity and release isolation.
- Globally unique numeric gene resolves taxon and reuses cache.
- Resume rejects changed release or input.
- Login HTTP 200 foreign redirect and partial window are rejected.
- Javascript openid redirect requires browser authentication.
- Cookie file is private and invalid contents are not in error.
- Metagenome detail without taxon is rejected before request.
- HTTP 200 embedded server failure is not a missing gene.

## Automatic taxon discovery

Source: [test_img_taxon_discovery.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_taxon_discovery.py).

- Exact search persists taxon name and genome before scaffold mapping.
- Auth failure prevents search and negative cache.
- Missing and ambiguous are distinct.
- Wrong identity or link never enters cache.
- Numeric gene uses only its official same origin genome link.
- Batch driver discovers maps exports and reuses without HTTP.

## IMG/VR source cache

Source: [test_img_vr_cache.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_vr_cache.py).

- Verified member and reusable object.
- Bad checksum and ambiguous members rejected.

## IMG/VR membership

Source: [test_imgvr_membership.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_imgvr_membership.py).

- Exact IDS collisions legacy and one to many.
- Stored zip stream checksum and reuse.
- No fuzzy header parsing.
- Concatenated gzip cannot silently drop records.
- Release source must have identical bytes.

## IMG/VR parent-project source selection

Source: [test_imgvr_parent_projects.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_imgvr_parent_projects.py).

- Pair excludes CDS and wrong project taxon.
- Ready pair precedes archived bundle.
- Alternative GOLD fields and exact taxon bundle.
- Functional GFF precedes feature only GFF.
- Incomplete or truncated source is rejected.
- Exact parent selection deduplicates projects and excludes candidates.
- Ready projects download when restoration auth fails and resume uses cache.
- Full bundle selects functional annotation without indexing.

## IMG/VR sequence extraction

Source: [test_imgvr_retrieval.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_imgvr_retrieval.py).

- Native FAI offsets and invalid wrapping.
- Full original scaffold coverage requires same source.
- BGZF catalogue and random access reuse.

# Metadata-only batch validation

The metadata-only entry point resolves protein accessions to full parent IDs and
lengths. It does not fetch nucleotide sequences or translate CDSs. This review
extends the earlier IMG validation; it does not reclassify the earlier full-FASTA
experiment as metadata-only. Canonical evidence is
`Arch1_metadata_mapping_validation_20261114` in `data/project-evidence.json`.

## What the added tests check

| Check | Required behavior |
|---|---|
| Thousands of inputs | Process 5,001 unique synthetic proteins in bounded batches; retain repeated input rows and two parents per protein, with fewer than 20 fixture files |
| Restart | A failed middle batch does not stop a later batch; repeating the command retries only incomplete proteins |
| Provider isolation | A missing provider configuration file does not prevent another provider from completing |
| Durable metadata | Positive mappings survive transient failures and are reusable in a different output directory |
| Length validity | Reject zero, negative, fractional, boolean and nonnumeric lengths; never substitute CDS span |
| Exact versions | Do not substitute a newer NCBI nucleotide accession version |
| NR order | Complete public IPG mapping before internal ID queries; preserve the union |
| Authentication | Stop further live IMG batches after a confirmed browser authentication failure |
| No nucleotide acquisition | The metadata client rejects file downloads and nucleotide efetch |
| Input provenance | Reject reuse of an output directory for a different input/configuration |
| MGnify occurrences | A completed release index returns every saved occurrence without HTTP |
| Global MGnify index | Cover every source row, collapse only duplicate protein/block references, preserve all occurrences, reject changed sources/incomplete indexes, and use a single packed index column |

The metadata-only suite has 12 tests; the global-index suite now has four tests, including the benchmark validation below.
Regression checks also passed for IMG (110), NR (23), prior MGnify tests (27),
and the existing ID-list entry point (11). These are fixture checks; they do not
establish provider availability for every accession.

## Live Arch1 lookup

A fixed snapshot of the still-running Arch1 scan contained 10 unique proteins:
five IMG, three AGNOSTOS/GTDB, one MGnify and one NR. All ten received an official
parent accession and full scaffold length. No nucleotide sequences were downloaded
and no translation was performed. The MGnify release returned a full contig
length of 2,145 nt for MGYP001320896385. The initial selected-ID metadata scan
was slow because it examined the release's protein-ID column; it motivated the
separate all-protein index, not a repeated per-protein scan.

A second output directory reused the common metadata cache and completed in
2.13 seconds with identical mapping-table checksums. This measures cache reuse,
not uncached provider or global-index speed. The full input list, provider/source
configuration, source and output fingerprints, and validation receipts are linked
from the consolidated evidence. The HMM scan may subsequently add more Arch1 hits.

## Global-index pilot and limits

The compact pilot covered 4,915,200 metadata rows and produced 4,908,662 unique
protein/block references in a 13,519,970-byte index. It contained no duplicated
scaffold metadata. A 4,000-protein lookup recovered 4,229 occurrences in 1.96
seconds; a repeated lookup took 1.89 seconds. One protein took 0.067 seconds.
These timings include reading the original pilot metadata blocks, and are **not**
a benchmark of the final all-release index. The test checks exact returned
relationships and source positions, not nucleotide sequence identity. Final
index size and full-release performance must be measured after completion.

# MGnify index and benchmark tests

Source: [test_mgnify_global_index.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_mgnify_global_index.py).
All four tests passed. The fixture contains 6,001 metadata rows, repeated protein
IDs, and multiple source blocks; it is independent of the production release.

| Test | Setup and required result |
|---|---|
| Complete lookup and conservation | Build the single-column index; compare protein/block-pair counts with the fixture; recover every known occurrence for selected IDs; verify source row positions and lengths; return no records for an absent ID; reuse a completed index without rewriting it |
| Source identity and readiness | Reject lookup before a completion receipt exists; rewrite the source and reject the now-incompatible index |
| Batch adapter integration | Resolve selected IDs through the metadata-only adapter, with HTTP configured to fail if called; return a typed pinned-release absence for the negative control |
| Benchmark validation | Run two passes for batches of one and 50 IDs; require four measurements, direct source-row agreement for returned metadata, recovery of sampled source occurrences, and an empty result for an ID above the source maximum |

The production benchmark waits for validated index completion and records opening
time, repeated end-to-end lookup times, returned occurrence counts, index size and
process peak memory. It does not flush OS or network filesystem caches, so a first
pass is not a controlled cold-cache measurement. Checking returned rows and sampled
source occurrences does not independently prove that no occurrence is missing
elsewhere in the full release. Production timings belong in the consolidated
evidence after that benchmark finishes.

# First-occurrence scaffold extraction tests

Source: [test_mgnify_first_scaffolds.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_mgnify_first_scaffolds.py).
Six native integration tests passed. They exercise the C++ extractor with a
supplied binary, synthetic Parquet inputs and independently computed expected rows.

| Check | Required behavior |
|---|---|
| First source occurrence | Keep the first complete scaffold row when later rows change its name, length, assembly or pipeline; preserve first-seen order across source row groups and decoding batches, with one and four decoding threads |
| Bitmap boundaries | Retain IDs at zero, both sides of a 64-bit word boundary, above the unsigned 32-bit boundary and at the configured maximum |
| Invalid keys | Reject null, negative and out-of-range IDs without publishing a completed output |
| Scope and overwrite protection | A bounded pilot reads only the requested source groups; an existing output is not overwritten |
| Same-scan protein links | Write every input protein–contig pair, including repeated identical pairs, while retaining only the first row for each scaffold |
| Sorted-table lookup and restart | Sort both extracted tables concurrently, verify exact sorted rows and remove validated intermediates; reuse completed stages; remove the fixture source and resolve 3,500 proteins using only the final tables, plus an absent-ID control |

The extractor reads the five scaffold fields plus `protein_id` in one source
scan. One presence bit per scaffold ID selects its first row. All numeric
protein–contig pairs are written alongside it. No decompressed source file is
created. Final bitmap popcount must equal the number of scaffold rows written.
Two independent sorts then order the deduplicated scaffold table and compact
link table; source/output counts, schemas and ordered footer ranges are checked.
The first-assembly rule does not establish that later assemblies or descriptions
are interchangeable. Missing non-key attributes remain unchanged. The intermediate
Parquet link table includes repeated pairs; the SQLite migration collapses them
in persistent storage. Synthetic fixtures do not establish production lookup throughput.

# SQLite migration and batch lookup tests

Source: [test_mgnify_sqlite_index.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_mgnify_sqlite_index.py).
Five native integration tests exercise the same importer and reader used for
production. Fixtures include repeated pairs across batches, null attributes,
NaN pipeline values, one-to-many mappings and protein IDs above 32 bits.

| Check | Required behavior |
|---|---|
| Deduplication and batch lookup | Collapse repeated pairs, retain every distinct contig, and retrieve all expected links for 3,000 proteins from exactly two persistent tables; exercise the main provider adapter and report invalid metadata |
| Publication and retirement | Compare mappings and verify the copied database before publishing completion; delete only the two validated derived source tables and local build copy |
| Injected validation failure | Preserve both source Parquets and expose no completed receipt when the benchmark/validation stage fails |
| Unsorted input and missing scaffold | Reject reversed keys or a link without a scaffold; preserve source tables |
| Large IDs and changed database | Preserve large numeric protein IDs and refuse a database whose size or modification time changed after publication |

The native loader checks all link targets against its scaffold bitmap, reconciles
counts and runs SQLite `quick_check`. The publication copy receives a full SHA-256
check. Production sample comparisons and lookup benchmarks are recorded in the
completion receipt. Fixture results establish behavior, not full-release speed
or biological correctness. The first-assembly limitation remains unchanged.

# Normalized scaffold-index lookup tests

The fixtures below also exercise the shared sorted-key reader and the preceding
builder. Their frequency-selection checks apply to that builder, not the new
first-row extraction policy. Neither suite establishes production completion.

Source: [test_mgnify_scaffold_index.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_mgnify_scaffold_index.py).
All nine tests passed, together with 12 metadata-mapping, four earlier
MGnify index and three code-layout tests (28 checks). These validate two-table mapping and request
planning, not a completed production build or live sequence downloads.

| Test | Setup and required result |
|---|---|
| Thousands of IDs and source-independent lookup | Request more than 3,000 IDs, including one with 4,500 scaffold links spanning index blocks. Make the source Parquet unavailable, compare the joined rows with the fixture, collapse identical links, and return no rows for an absent ID |
| Grouped scaffold requests | Repeated occurrences and several proteins refer to one scaffold. Group by assembly/pipeline, request that scaffold once with all associated proteins, and report absent IDs or incomplete routes separately |
| Invalid scaffold attributes | Supply blank/null names and assembly IDs, zero/null lengths, and NaN/null pipeline versions. Log all four reasons for each affected scaffold, retain its original fields, and complete both tables |
| Conflict frequency and ties | Competing descriptions have 2,500 and 3,000 occurrences across batch boundaries. Select the latter; for an equal-count example use the fixed lexical tie-break. Continue and log both alternatives, exact counts and chosen descriptions |
| Readiness, scope and integrity | Reject an unfinished index and a pilot presented as full release; allow explicit pilot inspection; reuse an identical completed build without rewriting it; reject altered index data |
| Metadata-adapter integration | Remove the source metadata and prohibit HTTP. Resolve one protein to two scaffolds using the shared batch adapter and the two index tables |
| Stage restart | Remove only the unfinished-stage outputs in a fixture. Rebuild that stage while preserving the completed scaffold table's modification time |
| Duplicate reduction across boundaries | Supply 5,000 identical source relationships spanning stream batches. Retain one protein-scaffold link and one scaffold description for them |
| Batch benchmark integration | Make the original metadata unavailable. Complete repeated lookups at two batch sizes and an absent-ID control using only the normalized index; report zero source metadata blocks read |

The two tables retain numeric protein-to-scaffold links and one selected scaffold
description containing its name, full length, assembly accession and pipeline
version. The scaffold table is completed before protein links are built.
Conflicts and invalid description fields do not abort construction: the most frequent complete
combination is chosen and all alternatives are logged. The tests establish this
selection policy, not that every chosen description is biologically correct.

Grouping requests is tested. Network acquisition throughput, remote availability
and completeness of downloaded sequences are not established by these fixtures.
The index contains no nucleotide sequences. See the
[database structure](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/mgnify-database-structure.md)
for schema, cache roles, conflict policy and sequence routing.

# HMM plots after checkpoint restarts

Source: [test_hmm_score_plot.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_hmm_score_plot.py).
All five plot tests passed. Each fixture includes an original stopped table, a repaired
prefix, a new suffix, and a separate completed shard. No production search is
launched by these tests.

| Test | Setup and required result |
|---|---|
| Continuation replaces the stopped table | The original contains a boundary protein also present in the resumed suffix. Select the repaired prefix and suffix, count the boundary once, include new hits, and ignore an unfinished final line. The fixture yields four hits from four proteins across three source files |
| Completed shard takes precedence | Publish a completed shard table while old continuation files remain. Select only that published table for the shard; do not count either continuation part again |
| Prefix/suffix overlap is rejected | Insert the same protein into both parts. Abort plotting rather than silently double-count or deduplicate unexplained overlap |
| Modified prefix is rejected | Change the saved prefix after recording its checksum. Reject the snapshot rather than plot altered checkpoint data |
| Database-colored histogram conservation | Place three NR scores and one MGnify score in known bins; require source counts `[3,0,0,0]` and `[0,0,0,1]` to sum to the original histogram. An empty model retains zero counts |

The plotter also checks checkpoint manifest/shard identity and model-library
identity. These checks are implemented safeguards; the fixtures above do not
separately exercise every identity-failure branch.

The existing [progress tests](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_hmm_progress.py)
were rerun: all three passed. They cover before/after deltas and checkpoint rewinds,
repaired-prefix/suffix selection with separate hit-row and unique-protein counts,
and scheduler array-range matching. Thus eight reporting tests passed in this
update. They do not validate HMM biological classifications or establish that a
live search is complete.

Each model panel shows a gray histogram of total hit counts above separate
colored database score profiles, using the same bin edges. Each database row's
color intensity is scaled to its own peak; numbers at right give its total hit
count. Intensities therefore compare score distributions within a database,
not absolute abundance between databases. Empty rows mean no hits. Colors come
from external configuration and remain consistent across models. The underlying
database bin counts still sum exactly to the total histogram. Rendering checks
test header, legend, model-title and statistics placement; the PNG is also
visually reviewed for clipping and overlap.

Both live PNGs now use the same shard-selection procedure as the progress report.
A completed shard contributes its published table; a restarted shard contributes
its verified prefix plus suffix; otherwise the original partial table is used.
Inputs are read to captured byte lengths and incomplete trailing lines are ignored.
Separate optimized experiments are not automatically added to the main run.
Plots remain labeled partial until a validated merged result is supplied. The
snapshot counts, selected files and hashes are in the existing consolidated plot
evidence record, rather than a separate statistics document.

# Provider references

- [IMG/MER](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi): authenticated gene search, mapping and scaffold export interface.
- [IMG Gene Search form](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=GeneSearch&page=searchForm): available search fields and their scope.
- [IMG geneSearch.js](https://img.jgi.doe.gov/js/geneSearch.js): form construction used to verify the Gene ID query syntax.
- [JGI Data Portal](https://data.jgi.doe.gov/): separate project/file inventory service. A keyword search miss there is not proof that a protein is absent from IMG.

# HMM full-cluster planning and streaming checks

Sources: [test_hmm_cluster_members.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_hmm_cluster_members.py)
and [test_hit_expansion_columns.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_hit_expansion_columns.py).

| Check | Required behavior |
|---|---|
| Model overlap | Count one cluster once when its representative matches multiple models |
| Unindexed IDs | Count actual Parquet cluster rows; preserve an unindexed nonsingleton and explicitly report an absent representative |
| Continuation snapshot | Read the repaired prefix and continuation suffix, exclude a torn trailing line, and avoid the superseded original table |
| Invalid index | Reject repeated cluster-index keys rather than doubling their counts |
| Independent size audit | Count dictionary-coded cluster IDs directly; detect an intentionally incorrect NMEMBER and preserve expected/observed discrepancies |
| Balanced streaming plan | Partition whole clusters by member weight while retaining locality; complete streams cover every selected cluster once without a FASTA file |
| Completion and submission permission | Never prepare or submit while a representative shard is incomplete; a plan exceeding the file threshold remains unsubmitted without explicit file-count approval |

The real bounded pilot reads one indexed DeepClust cluster directly from the
sequence Parquet and streams every member through the production length filter
and the same 68-model library. It verifies extraction/filter counts, completion
receipts and unchanged representative model scores/E-values. Its measurements
are in the consolidated evidence. It does not independently validate every
cluster size, prove all expanded members are recombinases, or predict farm-wide
throughput. The separate direct row-count audit addresses index-size validation.

# Full SRC–MGnify run-comparison checks

Source: [test_src_mgnify_run_comparison.py](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/tests/test_src_mgnify_run_comparison.py).
All three synthetic tests passed. They create small accession Parquets and a
compressed MGnify assembly/run mapping; they make no provider requests.

| Check | Required behavior |
|---|---|
| Exact sets, row weights and unresolved scope | Two index buckets contain repeated SRC accessions and a non-SRC row. Count every SRC row, collapse run membership, retain multiple assemblies per run, keep an unresolved assembly outside the resolved run set, and verify every exported union row |
| Independent census mismatch | Reject a completed-looking index when its observed SRC row count differs from the supplied independent census |
| Changed mapping | Reject the MGnify input when its compressed-file SHA-256 differs from the completed mapping receipt |

The full-input analysis additionally checked all accession buckets, input
identities, SRC format validity, exact census agreement, assembly/run uniqueness,
mapped/unresolved consistency and gzip export integrity. Independent extraction
of run tokens from the raw MGnify mapping reproduced its run set and zero SRC
intersection. Measurements and fingerprints are consolidated under
`SRC_MGnify_full_SRA_run_comparison` in the evidence file. The
[separate comparison PDF](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/reports/src-mgnify-sra-comparison.pdf)
explains the scope: the tests do not resolve missing MGnify provenance or establish
protein-sequence or biological-sample overlap.
