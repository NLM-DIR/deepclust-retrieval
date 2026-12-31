---
title: "DeepClust: tests and validation"
author: "DeepClust retrieval project"
date: "23 December 2026"
---

# Scope and outcome

## LOGAN read recruitment from an SRA accession (23 December 2026)

The paired `--run` workflow sends reads from `fastq-dump -Z` directly into minimap2. The reader takes an accession. Job-local VDB settings disable both persistent and temporary disk caching. A reader error stops the pipeline. The workflow also checks the mapper exit status, spot count and base count before assembly. It retains selected pairs for assembly and does not stage a full SRA archive or verify its checksum.

Four tests in `tests/test_logan_sra_stream.py` passed using the actual SRR6478866 settings and LOGAN hit contigs. The tests checked the reader's cache settings, piped the first two spots into minimap2, rejected a local file in accession mode and confirmed that an invalid reader option caused failure. An independent system-call trace of the two-spot reader showed no file creation or write opens after both cache switches were set. This trace covers the short test. It cannot establish complete read recovery or protein identity.

To repeat the tests, set `LOGAN_STREAM_SETTINGS` to the absolute path to the run's `settings.json`. Keep the corresponding `mapping_settings.json`, hit contigs and configured tools accessible. Run `python3 -B tests/test_logan_sra_stream.py -v` from the repository root. The tests contact NCBI only when explicitly enabled.

## LOGAN run streaming (14 December 2026)

The focused suite passed nine tests across the single-protein MERC driver, the SRC/MERC batch driver and CLI configuration. The streaming fixtures use real curl, zstd and TBLASTN executables with a small compressed FASTA. They check retrieval of a full matching contig, failure when the source disappears on a new search, publication of successful runs alongside failed runs, and resumption of a completed run from its own output. The missing-arguments test checks that a cache path is absent from the required inputs.

Separately, the LOGAN50 contig retriever streamed two public c1.0 objects and recovered both requested source contigs (17,633 and 11,715 nt) with the original identifiers. These lengths describe identifier-based retrieval. The fixture search used a local file URL and does not establish biological hits for those two runs.

## Local IMG metadata export mapping (10 December 2026)

`test_img_local_metadata.py` uses an in-memory Arrow dataset and mapping cache;
one direct-entry-point fixture also uses an explicitly configured VAST scratch
directory. Seven automated cases passed: exact native-ID matching while
preserving the original input ID, an explicit input native ID, disambiguation
by known taxon, refusal to cache ambiguous taxa or missing/conflicting lengths,
metadata-only and direct mapper results without an online lookup, and fallback
to the prior mapper when a local scaffold length is missing. Two existing
tests also passed: the IMG taxon/index ambiguity test and the metadata-only
invalid-length test. The fixtures did not download nucleotide sequences or
perform data-integrity checks. They do not establish performance or coverage
on the full 511-GiB export, and they do not validate remote IMG retrieval.

A separate exact-ID lookup read one already-downloaded export Parquet file.
`JGI24215J29973_10000032` resolved to taxon `3300002345`, scaffold
`JGI24215J29973_1000003`, length 981 nt, coordinates 832–957 on the plus
strand. This demonstrates a local metadata lookup for one record; it is not a
full-export scan, performance benchmark, sequence download, or integrity check.

After relocating the command-line scripts, the path-registry checks passed and the eight commands with a help option ran from outside the checkout. The original extraction script has no help mode, so it was preserved without running an extraction. A broad fixture run was stopped after it started using system temporary space; the full suite was not completed.

The compressed assembly cache is tested with two simultaneous readers, distinct
contigs, a record spanning BGZF blocks, cache reuse after removal of the downloaded
gzip, and the absence of a persistent uncompressed FASTA. A separate legacy-index
fixture checks compatibility with existing uncompressed indexes; duplicate FASTA
identifiers fail without deleting the source. These are local
synthetic checks, not a live MGnify download or a benchmark of full assemblies.
NCBI retrieval fixtures verify exact accession and length, and that an existing
sequence is ignored in favor of a direct request without creating a nucleotide
sequence cache. A two-protein batch fixture also checks that one shared contig
appears once in the combined output. The internal and public error paths retain
their original roles.

Indexed BGZF reads were compared against the original IMG project FASTA,
including byte ranges across blocks. The selected-scaffold tests exercise
reopening the cache, duplicate publication, corrupted objects and conflicting
sequences. The MGV adoption test checks the BGZF signature, decoded content,
logical index and independent file storage. Each of six TOPAZ assemblies was
compared with the decoded contents of a fresh, checksum-verified OSF download.

The JGI tests cover full OAuth JSON, a bare token and a bearer-prefixed line,
missing or malformed credentials, and refresh-token rotation in a single JSON
file. A live account query and project-file request both returned HTTP 200
with a full OAuth response supplied as the credential file.

The configuration check uses the current operator's home directory when
checking scripts for personal paths. It does not rely on a particular user's
home path. The site-configuration changes were checked with the actual local
configuration and a real NR protein accession; no live database lookup was run
for this change.

The December 1 inventory contains 303 test methods across 88 modules. Python unittest discovery loaded 306 cases with no import errors. This was a discovery check. The complete suite was stopped before the cleanup, and no full post-cleanup run was performed. The cleanup removed 149 methods relative to the previous commit, including tests that substituted provider replies, worker output, or scheduler states. Local transport and cache checks exercise the implementation with controlled inputs. Historical fixture counts below describe their original runs.

The shared-cache and MGnify recovery regression run passed 44 fixture tests.
It checks that separate jobs reuse an explicitly supplied HTTP cache, that a
missing or job-local cache path is rejected before creating job files, and that
MGnify audit and retry SQLite connections close after use. Fixtures use synthetic
records and mocked services; they do not establish current provider availability.
An additional 27-test regression run passed, including a fixture verifying that
the configured MGnify metadata Parquet path reaches the bulk mapping command.
Fourteen IMG fixture tests passed after removing project-file symlink creation.
The new fixture checks that project membership is recorded in SQLite and the
complete object remains retrievable without a filesystem link. It does not test
live provider access or validate every existing cache object.
The follow-up link-free provider and taxonomy run passed 12 fixture tests; a
separate two-test NovelFams run verifies its saved object path without links.
Taxonomy source files and the derived category lookup use explicit directories.
The two-test taxonomy suite also passed with separate source and category
directories, including a fresh build and resume against synthetic taxonomy data.
An MGV fixture also checks that an adopted FASTA and index are independent
files with one link each, and that SQLite records the actual object path.
Seven TOPAZ, MGV and NovelFams fixture tests passed. TOPAZ fixtures verify that
request receipts stay outside the shared cache, concurrent mapping updates are
merged, concurrent inventory updates are retained, and concurrent requests for
one annotation use one download.
Twenty-two Metaclust, AGNOSTOS, MetaEuk and TOPAZ fixture tests passed after
moving request queues and status files to job outputs. The JGI fixture checks
that its queue and report are job-local while source caches remain separate.
The common-cache fixtures check that legacy mappings are retained, distinct
locations on the same contig remain separate, job-local paths do not create
duplicate occurrences, and MGnify cache completion is reused only for the
matching pinned metadata release. These checks use synthetic records.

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

Set `DEEPCLUST_TEST_TMP_ROOT` to an existing writable directory on your VAST allocation. The suite creates temporary fixture databases there. NumPy, SciPy, Matplotlib, and NetworkX are included in the project requirements for plotting and graph tests. Run the full suite from the checkout root. To select only IMG fixtures, append `-p "test_img*.py"`.

```bash
TMPDIR="${DEEPCLUST_TEST_TMP_ROOT:?set a VAST fixture directory}" \
  DEEPCLUST_TEST_TMP_ROOT="$DEEPCLUST_TEST_TMP_ROOT" \
  .venv/bin/python -m unittest discover -s tests -v
```

An earlier invocation with the system Python could not import two IMG/VR modules because PyArrow was absent. The complete suite was rerun in the repository environment and passed. That environment error was not a failed biological or mapping assertion.

For an authorized live test, supply the normal driver with explicit protein input, shared cache paths, output directory, source settings and a private browser cookie jar:

```bash
.venv/bin/python scripts/deepclust/providers/img/retrieve_img_batch.py \
  --config /absolute/path/validation-config.json
```

The configuration and receipts for the completed live test are located by the canonical evidence record. To repeat the empty-cache test, use a new small test mapping database; do not remove production cache entries. To check reuse, repeat the same configuration and compare request logs and output checksums. Keep browser credentials out of Git and reports.

# Historical automated test inventory

The following inventory lists every executed test, grouped by the component under test. Descriptions are readable forms of the test names. Exact method names, source paths and source checksums are preserved in the evidence record. Parameterized subcases are included within their parent test and are not counted as additional tests.

## Acquisition policy

Source: [test_img_acquisition_policy.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_acquisition_policy.py).

- Full remote project files blocked before network.
- Existing cached project data reused without network.
- Old restoration command is blocked before queue or token access.

## Expanded-table mapping

Source: [test_img_batch_mapping.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_batch_mapping.py).

- Three concurrent batches retain successes when another fails.
- Rejects wrong identity length and link.
- Paginated batch then reuse without HTTP.
- Missing inputs skipped and valid returned mapping retained.

## Complete batch retrieval

Source: [test_img_batch_retrieval.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_batch_retrieval.py).

- Both caches failures duplicates and every input accounted for.
- Import requires whole record and exact digest and handles new input sets.

## Project-cache contigs

Source: [test_img_cached_contigs.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_cached_contigs.py).

- Full contig dedup and all blast columns preserved.
- Native numeric gene with project and readonly.
- Multiple immutable versions are retained and can be pinned.
- Parallel project metadata writers keep JSON and database consistent.

## Common sequence cache

Source: [test_img_contig_cache.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_contig_cache.py).

- Three exports use independent sessions and limited run resumes.
- Download publishes shared objects before next export and resumes.
- Cross job reuse and idempotent publication.
- Corruption length and conflicting versions are not silently reused.

## Direct scaffold exports

Source: [test_img_direct_download.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_direct_download.py).

- Direct request rejects more than ten before HTTP.
- Progress stream cannot extend total request deadline.
- Direct mapped download does not read or mutate cart.

## Export deadlines

Source: [test_img_export_deadline.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_export_deadline.py).

- Timeout is retried and validated before acceptance.
- Actual stalled HTTP process is terminated by deadline.

## Compatible source-file selection

Source: [test_img_file_selection.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_file_selection.py).

- Archived complete annotation beats ready rna track.
- Matching annotated fna beats ready raw contigs.
- No compatible pair rejects raw FASTA and rna tracks.
- Bad source pairs cannot publish complete index.
- Legacy false complete index is not reused.
- Cached repair preserves hits and keeps archived project unresolved.

## Download batching and resume

Source: [test_img_mapped_downloads.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_mapped_downloads.py).

- 5000 batch bound and resume preserve verified results.

## Permanent mapping and annotation cache

Source: [test_img_mapping_cache.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_mapping_cache.py).

- Names persist with history without changing parent mapping.
- Persists aliases and one to many without an HTTP request.
- Success is durable when another request in window fails.
- Import retains versioned rows without asserting complete response.

## Explicit missing-FASTA responses

Source: [test_img_missing_fasta.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_missing_fasta.py).

- Only exact scaffold message is skipped.
- Common report keeps the latest observation across resume.
- Sidecar is required to account for missing DNA.
- Direct resume preserves positive DNA and missing report.
- Isolated worker preserves partial valid response.

## Parallel mapping

Source: [test_img_parallel_mapping.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_parallel_mapping.py).

- Error stops mapper without retry.
- Mapping sessions are independent and concurrency is bounded.

## Project-list comparison

Source: [test_img_project_comparison.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_project_comparison.py).

- Exact sets and unresolved identifier accounting.

## Source-project scaffold recovery

Source: [test_img_project_scaffold_recovery.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_project_scaffold_recovery.py).

- Exact original or canonical ID preserves complete records and offsets.
- Duplicate or partial matching source record is rejected.
- Verified scaffold alias is permanent and conflicts stop before reuse.
- Resume rejects changed configuration without overwriting request.

## Protein-name retrieval

Source: [test_img_protein_names.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_protein_names.py).

- Offline import fingerprint and idempotence.
- Backfill reuses names preserves parents and resumes.
- Numeric gene missing taxon is reported without guessing.
- Parallel batches checkpoint success even when peer fails.

## Request retries

Source: [test_img_request_retry.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_request_retry.py).

- Delayed recovery and sanitized retry event.
- Retry limit and no authentication retry.
- Mutation is not blindly reposted but export is retryable.

## Requested-record extraction

Source: [test_img_requested_contigs.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_requested_contigs.py).

- Exact requested IDS and full contig preserve duplicate input rows.
- Requested sequence duplicate IDS rejected.
- Only exact native attribute matches.
- Gzip sources with checksum names.
- Official scaffolds use taxon without annotation and keep missing occurrences.

## Mapping checkpoint/replay

Source: [test_img_requested_mapping.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_requested_mapping.py).

- Unmapped report survives replay without duplicate rows.
- Interrupted window replayed and input changes rejected.

## Restoration-capacity checks

Source: [test_img_restoration_capacity.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_restoration_capacity.py).

- Zero staging space blocks post without recording uncertain submission.
- Accepted request is polled without requiring new staging space.
- Locally cached file does not require restoration.
- Missing capacity is not reported as disk full.
- Sufficient staging but exhausted personal quota is distinct.
- Sufficient capacity passes.

## Restoration/download workers

Source: [test_img_restoration_download.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_restoration_download.py).

- New failure is retried during ready queue with fairness.
- Retry cooldown and deadline respected.
- Pair uses compatible queued versions instead of arbitrary cache roles.
- Http500 is retried and bundle prepared after success.

## Full-scaffold retrieval and response validation

Source: [test_img_scaffold_retrieval.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_scaffold_retrieval.py).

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

Source: [test_img_taxon_discovery.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_taxon_discovery.py).

- Exact search persists taxon name and genome before scaffold mapping.
- Auth failure prevents search and negative cache.
- Missing and ambiguous are distinct.
- Wrong identity or link never enters cache.
- Numeric gene uses only its official same origin genome link.
- Batch driver discovers maps exports and reuses without HTTP.

## IMG/VR source cache

Source: [test_img_vr_cache.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_img_vr_cache.py).

- Verified member and reusable object.
- Bad checksum and ambiguous members rejected.

## IMG/VR membership

Source: [test_imgvr_membership.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_imgvr_membership.py).

- Exact IDS collisions legacy and one to many.
- Stored zip stream checksum and reuse.
- No fuzzy header parsing.
- Concatenated gzip cannot silently drop records.
- Release source must have identical bytes.

## IMG/VR parent-project source selection

Source: [test_imgvr_parent_projects.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_imgvr_parent_projects.py).

- Pair excludes CDS and wrong project taxon.
- Ready pair precedes archived bundle.
- Alternative GOLD fields and exact taxon bundle.
- Functional GFF precedes feature only GFF.
- Incomplete or truncated source is rejected.
- Exact parent selection deduplicates projects and excludes candidates.
- Ready projects download when restoration auth fails and resume uses cache.
- Full bundle selects functional annotation without indexing.

## IMG/VR sequence extraction

Source: [test_imgvr_retrieval.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/aaa07af6e801cfd7fecf273083db00b25ac077b4/tests/test_imgvr_retrieval.py).

- Native FAI offsets and invalid wrapping.
- Full original scaffold coverage requires same source.
- BGZF catalogue and random access reuse.

# Metadata-only batch validation

## IMG concurrency and local taxon lookup regression

The single `scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only` entry point uses the existing
parallel expanded-table mapper. The IMG configuration supplies both
`mapping_batch_size` and `mapping_workers`; the provider window is their product.
Taxon discovery remains automatic within the same command. No nucleotide
sequence is requested by these tests.

The entry-point fixture processes 511 proteins with 1, 5 and 10 workers. It
checks actual overlapping worker calls, a maximum of 50 proteins per HTTP batch,
complete output accounting and discovery of an initially missing taxon. Existing
parallel-mapper fixtures check that successful batches remain in the shared cache
when another batch fails. These fixtures mock IMG HTTP responses; live timings
are recorded separately in `IMG_mapping_parallel_performance_20261116` in the
consolidated evidence file.

The local taxon fixture preserves duplicate and ambiguous taxon observations and
checks the query plan for the existing provider/protein index. SQL `DISTINCT`
is unnecessary because the caller already collects taxa in a set; on the live
cache it caused SQLite to choose the taxon-ordered index and scan the provider's
relationships for each protein. The corrected query requires no new index or
database copy.

The taxon-discovery regression fixtures also verify that an unreadable table is
retried with the configured delays, that an exhausted batch does not discard
earlier results or prevent later batches from being searched, and that an
authentication failure stops further discovery without retrying. Failure reasons
are assigned only to the affected batch. A live HTTP-200 response without a
recognizable table was followed by a successful response for the same 50 IDs;
this does not establish that any of those proteins were absent. The original
response body was not retained, so its exact server-side failure remains unknown.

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

The metadata-only suite has 13 tests; the global-index suite now has four tests, including the benchmark validation below.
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

# Earlier MGnify block-index fixtures

[test_mgnify_global_index.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_mgnify_global_index.py)
contains four previously passing synthetic checks: occurrence conservation,
source/readiness rejection, metadata-adapter integration and benchmark output
validation. This source-dependent block index is superseded for local production
lookup by the two-table SQLite format. These fixtures are retained as code
coverage, not instructions to recreate the index or repeat production benchmarks.

# First-occurrence scaffold extraction tests

Source: [test_mgnify_first_scaffolds.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_mgnify_first_scaffolds.py).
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

Source: [test_mgnify_sqlite_index.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_mgnify_sqlite_index.py).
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
counts and runs SQLite `quick_check`. The standard builder fixture includes a copy SHA-256 check. That fixture behavior
does not override the current user waiver or prove the production copy passed
that check. Sample comparisons are recorded only if actually completed. Fixture results establish behavior, not full-release speed
or biological correctness. The first-assembly limitation remains unchanged.

# Earlier normalized-Parquet fixtures

[test_mgnify_scaffold_index.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_mgnify_scaffold_index.py)
contains nine previously passing checks covering thousands-of-ID lookup,
grouped routing, invalid attributes, frequency/tie selection, readiness,
metadata-adapter integration, stage restart, duplicate collapse and benchmark
output. This earlier builder's frequency-selection policy is **not** the current
first-row policy. Its fixtures do not establish the SQLite database's integrity,
production completion or download performance.

# Current MGnify validation boundary

The VAST SQLite copy's byte count was checked. No full database checksum or
completed whole-database integrity result is claimed. The earlier synthetic
fixtures do not establish full-release integrity or benchmark equivalence.

Completed model-specific live analyses loaded each requested MGnify protein list
into an in-memory table and executed one indexed query. Saved selected/missing-ID
lists and length-count files reconcile with every histogram bin; figures were
visually checked. No repeated database lookup was used to verify those counts.
These checks establish the plotted batch outputs, not complete source-assembly
coverage or a passed whole-database integrity test. Exact input fingerprints,
counts and timings are in the `Phage_integrase_MGnify_representative_scaffold_lengths`
and `rve_MGnify_representative_scaffold_lengths` evidence records.

# HMM plots after checkpoint restarts

Source: [test_hmm_score_plot.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_hmm_score_plot.py).
All six plot tests passed. Checkpoint fixtures include an original stopped table,
a repaired prefix, a new suffix and a completed shard. A separate merged-table
fixture checks exact score-frequency aggregation. No production search is launched.

| Test | Setup and required result |
|---|---|
| Continuation replaces the stopped table | The original contains a boundary protein also present in the resumed suffix. Select the repaired prefix and suffix, count the boundary once, include new hits, and ignore an unfinished final line. The fixture yields four hits from four proteins across three source files |
| Completed shard takes precedence | Publish a completed shard table while old continuation files remain. Select only that published table for the shard; do not count either continuation part again |
| Prefix/suffix overlap is rejected | Insert the same protein into both parts. Abort plotting rather than silently double-count or deduplicate unexplained overlap |
| Modified prefix is rejected | Change the saved prefix after recording its checksum. Reject the snapshot rather than plot altered checkpoint data |
| Database-colored histogram conservation | Place three NR scores and one MGnify score in known bins; require source counts `[3,0,0,0]` and `[0,0,0,1]` to sum to the original histogram. An empty model retains zero counts |
| Exact score-frequency aggregation | Compare repeated-score counters against the expanded NumPy histogram and median, including an even-sized sample, an empty model and repeated protein IDs. Reject a merged table whose receipt checksum differs |

The plotter also checks checkpoint manifest/shard identity and model-library
identity. These checks are implemented safeguards; the fixtures above do not
separately exercise every identity-failure branch.

The existing [progress tests](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_hmm_progress.py)
were rerun: all three passed. They cover before/after deltas and checkpoint rewinds,
repaired-prefix/suffix selection with separate hit-row and unique-protein counts,
and scheduler array-range matching. Together with the six plot fixtures, nine reporting tests passed. They do not validate HMM biological classifications or establish that a
live search is complete.

For large merged results, the collector stores frequencies of distinct scores
rather than one floating-point object per hit. Integer weights reproduce the
original histogram and exact median. Unique accession counts remain exact sets;
they are not sequence-deduplicated or approximate. The plot scope is configured
explicitly for representative or full cluster-member hits.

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

## MGnify model-batch selection and ordered lookup

Three fixtures in `test_mgnify_model_selection.py` passed. Two selection tests
check one-pass selection of both models, exclusion of other source labels,
within-model deduplication, numeric-ID ordering, preservation of a shared protein
across models, no overwrite and changed-input rejection before writing requests.
The mapping script verifies the selection checksum and original input fingerprint.

An additional in-memory SQLite fixture checks the two-stage lookup: retrieve
indexed protein-to-contig links, then fetch each distinct contig's length once
in primary-key order. A shared scaffold contributes its number of linked
selected proteins to the histogram. Zero lengths, absent scaffold rows and
proteins with both valid and invalid parents retain distinct mapping outcomes.
The fixture reconciles five links, four contig lookups and three valid links.
It creates no on-disk database and does not establish full production coverage.

The real source database is opened read-only on VAST. Requested tables and
compact link arrays stay in memory; no database copy or FASTA is created.
Saved length frequencies support later plots and regression without repeating
the database query.

# Provider references

- [IMG/MER](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi): authenticated gene search, mapping and scaffold export interface.
- [IMG Gene Search form](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=GeneSearch&page=searchForm): available search fields and their scope.
- [IMG geneSearch.js](https://img.jgi.doe.gov/js/geneSearch.js): form construction used to verify the Gene ID query syntax.
- [JGI Data Portal](https://data.jgi.doe.gov/): separate project/file inventory service. A keyword search miss there is not proof that a protein is absent from IMG.

# HMM full-cluster planning and streaming checks

Sources: [test_hmm_cluster_members.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_hmm_cluster_members.py)
and [test_hit_expansion_columns.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_hit_expansion_columns.py).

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

# Exact HMM model-intersection counting

The [intersection counter](../src/deepclust/hmm_model_overlap.cpp) keys on the
unchanged full protein accession and represents its distinct model memberships
with two 64-bit masks. A synthetic fixture contains four protein IDs: one
matching all 68 models, one matching models 1 and 68, and two matching one model
each. Repeating a protein–model row must not increase its membership count.
The fixture passed: 73 input rows reduce to 72 distinct protein–model pairs,
four proteins, two single-model proteins and two multi-model proteins. The
compressed intersection export contains only the two multi-model proteins.
This checks the model-64 boundary and row deduplication; it does not assess
biological specificity or recover matches excluded by the original GA cutoff.

The exact-two-model graph additionally reconciles all pair counts with the
multiplicity-2 total. Summed node degrees equal twice the number of nonzero
pairs; summed node protein counts equal twice the number of proteins in those
pairs. HTML inspection verified all 68 model nodes and 566 nonzero edges,
including the zero-degree model. JavaScript passed `node --check`, and the PNG
was visually inspected. Browser execution of the interactive controls was not
tested. The figure preserves all nonzero pairs and uses logarithmic edge colors.

The color audit independently recounted all 23,016,624 multi-model protein rows
and reproduced every one of the 566 exact-two-model pair counts, totaling
19,482,376 proteins. All 566 rendered SVG edge colors matched the independently
computed logarithmic color mapping. The original varying transparency was
removed because it washed out the colors relative to the opaque legend.
Both outputs now use opaque edges, with the maximum count shown on the scale.
The regression test in `tests/test_hmm_pair_graph.py` checks actual Matplotlib
artists and HTML edges at counts 1, 100 and 10,000 against the endpoints and
midpoint of the logarithmic legend, verifies opacity and increasing width,
and preserves a zero-degree node. The test passed without writing files.

# HMM pair-region classification checks

The six tests in `tests/test_hmm_pair_regions.py` exercise the independent
batch analysis in `scripts/deepclust/hmm/analyze_model_pair_regions.py`:

- Coordinates are 1-based and inclusive: sharing one terminal amino acid counts
  as one aligned overlapping position.
- Disjoint alignment and envelope intervals are distinguished from disjoint
  alignments with overlapping envelopes. The latter remain boundary-ambiguous.
- All reported domains participate. An additional overlapping domain prevents
  a false separation call; duplicate or overlapping intervals are unioned before
  lengths are calculated.
- Missing domain coordinates, inconsistent target lengths and invalid interval
  ordering are unresolved conditions, not evidence for fusion.
- Fixed-seed reservoir selection reproducibly draws without replacement,
  respects the configured population range and skips excluded rare pairs.
- A four-protein batch checks exhaustive pair selection, domain extraction,
  mixed pair classifications, retained graph counts and reuse of verified
  extraction files. Missing-coordinate proteins are absent from the primary
  analysis table and written to a separate exclusion log. Pair summaries use
  coordinate-eligible examples for their assessment. A changed selection
  configuration is rejected.

All six region tests and both visualization tests passed. The clustered-heatmap
test checks usable denominators, symmetric fractions, measured zero versus
missing observations, the masked diagonal, reproducible ordering and rejection
of an impossible overlap count. Fixture
files were created under the explicit VAST test directory and removed after
testing. Independent residue-position sets reproduced the outcomes for all
6,290 checked proteins; the graph contains none of the 678 coordinate exclusions.
These tests validate coordinate handling and bookkeeping; disjoint
domains alone do not prove evolutionary fusion or an assembly error.

# Full SRC–MGnify run-comparison checks

Source: [test_src_mgnify_run_comparison.py](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/tests/test_src_mgnify_run_comparison.py).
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
[separate comparison PDF](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/reports/src-mgnify-sra-comparison.pdf)
explains the scope: the tests do not resolve missing MGnify provenance or establish
protein-sequence or biological-sample overlap.

# Parquet suffix speed experiment

The one-time probe streamed
10,000 proteins from a verified last-hit accession and filtered Parquet row,
using the original host, model fingerprints, HMMER settings and length rule.
No FASTA was written. It completed in 76.54 seconds (130.66 proteins/s); all
5,050 sequence-hit and 5,026 domain rows matched the original exactly.

A subsequent simultaneous 45-second observation in the same Parquet region
measured 20.09 proteins/s for the original and 19.49 for the independent process.
These buffered last-hit changes cover nearby, different proteins. No useful
restart advantage was demonstrated; only the duplicate experiment was stopped.
The full-cluster follow-up evidence entry preserves input IDs, checksums, cursor
and receipts. Output agreement validates the sample, not a production
prefix/suffix merge. Independent results were not merged into production.


# All-model MGnify scaffold-length batch

`tests/test_mgnify_all_model_lengths.py` contains four passing fixtures. SQLite
fixtures use `:memory:` with `temp_store=MEMORY`; no disk database is created.
The batch procedure checks model membership and retrieves distinct scaffolds
once while retaining one length count per matching protein–scaffold link.

| Check | What is exercised | Required result |
|:--|:--|:--|
| Shared models and parents | A protein matches two models; proteins share a scaffold; one protein has both a valid and a zero-length parent; another parent is absent | Correct per-model selected, linked and valid-protein counts; shared scaffolds retain their per-protein weights; invalid parents remain distinct from absent protein links |
| More than 64 model bits | One protein belongs to models 1 and 70 | No truncation at the 64-bit boundary; both models receive the length |
| Empty and constant-length selections | No lengths, or six links of exactly the same length | Empty selection is explicit; all six equal-length links remain in the histogram and percentiles |
| Regression limits | An exact log–log relationship, empty data, fewer than three populated tail bins, or constant bin counts | Correct fitted slope/R² where estimable; otherwise an explicit no-fit status, without a fabricated line |

The complete all-model link audit independently verifies the merged source
checksum and source/model row counts, collapses repeated MGYP/model memberships,
reuses compatible completed model lookups, and queries remaining IDs through the
SQLite links primary key. The batch length calculation must reconcile every
model's linked and missing counts against that audit and every valid/invalid
protein–scaffold link against its histogram. These checks validate this output;
they do not replace a full integrity check of the global SQLite database or
establish current MGnify sequence-catalogue membership for link misses.

# Public project catalogue and composite-ID recovery

The updated batch path was checked with 37 targeted fixtures covering taxon discovery, batch retrieval, parallel mapping, metadata exports and project comparisons. The initial run passed all behavioral assertions but two new fixture databases were left open during NFS cleanup. Closing those connections fixed both cleanup errors; both affected tests then passed. No database fixture was created on system temporary storage.

New checks verify that a base GOLD project remains only a candidate until the unchanged composite gene ID and numeric taxon are confirmed on the returned page; wrong genes and taxa never enter the permanent cache; authentication failure prevents fallback requests; and an unreadable alternative candidate is not silently discarded to manufacture uniqueness. A 1,000-input fixture exercises bounded concurrent lookup with one shared cache. Project-type fixtures separately count exact projects, candidate composite labels, distinct candidate projects and protein rows, including missing types and overlapping project IDs.

In the live six-protein test, five taxa had been verified previously, while `Ga0007410J51695_12439971` had no cached taxon. The new fallback verified taxon 3300003574 for that unchanged ID. The normal batch mapper then returned all six protein-to-scaffold relationships and five distinct lengths. All six scaffold mappings were live cache misses. A later metadata-classification repeat reused those relationships. Neither run requested DNA or checked translation. This is not proof that every legacy label can be recovered or that every scaffold sequence is downloadable.

The public GOLD refresh completed with 463,255 analysis projects, 641,388 sequencing projects and 248,231 IMG-linked taxa. The completed full-Parquet project-label inventory was joined to the new index; 19,209 exact project IDs reconcile to 13,493,647,219 protein rows. Candidate Ga/J associations are reported separately. Counts, source fingerprints and live records are retained in the canonical evidence rather than independent statistics documents.

# IMG scaffold-length reports

Two additional tests check project-wide and model-selected counting. The project test requires an exact taxon ID, contiguous positive length intervals and bin counts that reconcile to the complete scaffold total; a different taxon, changed count or gap is rejected. The model test gives two overlapping model selections to one combined mapping request. It verifies one mapping of the union, deduplication of repeated protein/scaffold rows, separate counts for different proteins sharing a scaffold, multiple parents, and explicit unresolved proteins. Histogram totals reconcile to protein–scaffold links rather than unique scaffold counts.

Live statistics for all four AR20 RNA/DNA projects passed the same parser and count-reconciliation checks. The project PNG was visually inspected for labels, legends, shared axes and text overlap. It displays the provider's coarse native bins and exact means; it does not claim an exact-length reconstruction or nucleotide download. The ten-model workflow reuses the existing MGnify histogram/tail-fit implementation and the single IMG mapping command, with its provider label supplied externally.

# Bounded retries in the mapping-only driver

Five fixtures in `tests/test_metadata_batch_retry.py` check that transient adapter
failures are retried after configured delays, successful and partial relationships
survive, exhausted retries remain unresolved, and authentication or valid no-match
responses are not retried. SQLite busy/locked writes retry the transaction without
repeating provider requests; other SQLite operational errors are reported with
their symbolic error code and are not automatically treated as locks.

The model-length fixture also checks that a completed mapping report containing
unresolved proteins still produces distributions from the recovered relationships.
A nonzero command exit alone does not establish a usable report: its completion
state and requested-protein count must also match.

All nine targeted retry, length-report, authentication-stop and partial-metadata
tests passed. These fixtures validate error handling, not the cause of a historical
batch that recorded only `OperationalError`; its original SQLite error code was
not captured and cannot be reconstructed from that label.

# Combined MGnify model figure

The combined-figure fixture checks that full-member and representative selections
remain distinct even when they share a model name; full-member panels are ordered
by selected-protein count; an empty distribution remains explicit; and only one
PNG is written. An inconsistent histogram total is rejected before replacing a
previous image. Seven targeted MGnify/IMG length-report tests passed.

The real combined figure contains 68 full-member distributions and two labelled
representative-only comparisons. Its full-member regression parameters and fit
statuses match all 68 previous receipts exactly. The PNG was decoded and its
first and final panels visually reviewed. Regeneration used saved histogram
counts, with zero database queries; this is a presentation change, not a new
metadata-retrieval or sequence-validation result.

# Historical MGnify assembly-table validation

Four fixtures in `test_mgnify_assembly_index.py` validate lossless import and
indexed batch lookup, exact IDs, duplicate assembly values, `NA` placeholders,
missing IDs, and rejection of IMG accessions. The source archive is removed only
after complete table readback and source-sample comparison; lookup and a repeated
completed-build command work without that archive. An assembly-only fallback
keeps contig ID and length empty and does not count the result as a recovered
contig. A later verified contig supersedes provisional assembly-only cache rows
without retaining a false length gap. The legacy lookup route reads the table
without an HTTP request or a source archive.

A wrong expected source count and corrupted gzip CRC each fail the build, retain
the source, and withhold completion. The 25 targeted assembly-table, historical
lookup, metadata-mapping and retry tests passed. These fixtures verify the
procedure; full-release validation is recorded separately in its completion
receipt and must not be inferred from the fixture results.

# All-protein model-tree checks

The three tests in `tests/test_hmm_model_trees.py` passed. They verify that
three-model proteins contribute to every relevant pair, singleton proteins
contribute to the Jaccard denominator, the containment hierarchy selects the
closest qualifying larger parent, and the maximum spanning tree retains only
real model nodes. A disconnected model requires a zero-weight connector when
a single tree is requested. Equal-sized identical hit sets do not invent a
parent/child direction under the strictly-larger-parent rule.

The C++ counts-only path was independently checked on the existing 73-row
fixture: four unique proteins, 72 unique memberships, one duplicate collapsed,
correct per-model totals, singleton model sets retained, and no accession gzip
created. The full recount reproduces every earlier multihit model-set count and
accounts for all 144 repeated protein/model hit rows. These checks validate
set counting and graph construction, not biological ancestry or protein function.

# Short-query DIAMOND seed diagnostic and IMG session renewal

For I_unifasciatus_EVE, the complete full-search merge contained 375 accession hits and recovered 161 of 163 exhaustive member-scoring hits. Both absent accessions were located in physical BLAST volumes and their full sequences compared directly with Parquet output. A two-protein BLAST database reproduced their absence in seeded ultra-sensitive DIAMOND and recovery with exhaustive --swipe. Contiguous seed patterns 11111 and 1111 each recovered both at unchanged scores and E-values. Separate masking, gapped-filter, ungapped-threshold and indexing controls did not recover them. These are measured diagnostic outcomes, not a guarantee of whole-database custom-seed performance. Exact commands, source volume/OID, sequence hashes and original receipts are referenced by I_unifasciatus_two_seed_misses_20261120 in the consolidated evidence. No full-search output was patched.

The IMG browser check detected a redirect to sign-in despite a newly saved copied request. Activating the replacement Cookie values into the private Netscape jar and constructing a fresh client restored authenticated access. The copied request was parsed as data and never executed. Existing cached mappings were preserved. This validates that credential activation and a fresh session are necessary; it does not establish a fixed session lifetime or complete scaffold coverage.

The subsequent complete-shard five-position-seed replays recovered both target proteins with unchanged HSP statistics. Comparison against the original two shards found 41 original hits retained, 8 original hits lost and 2 gained. This check prevents presenting recovery of selected misses as equivalent whole-result sensitivity. A mixed-weight pattern library was rejected by DIAMOND. No original full-search result was modified.


A second complete-shard diagnostic used 60 distinct five-position patterns derived from the default ultra-sensitive patterns by retaining the first five required positions of each. It retained all 49 original hits across the two source shards and recovered the two missing proteins, giving 51 hits; every shared HSP row was unchanged. The two runs took 20.7 and 25.6 minutes. This demonstrates a settings-based recovery without patching in these two volumes, but is not a measured whole-database rerun or a general sensitivity guarantee. Full subject sets and all 16 HSP columns were compared in both directions.


# S_fiordicum mapped nucleotide retrieval validation

The frozen mapping table was checked against every retrieved exact nucleotide identifier and every known full length. All 4,003 NCBI accessions, 407 IMG scaffolds and 7 MGnify contigs were recovered. An independent public-NCBI comparison reproduced all 925 N-containing internal records exactly despite chunk warnings in the internal log. The final combined FASTA has no duplicate identifiers, and every retrieved mapping refers to an exported record. All four LOGAN run databases passed full blastdbcheck before source-download removal; extracted full contigs were checked against the search subject lengths and saved checksums. LOGAN similarities remain candidate evidence. No nucleotide translation was tested or requested.

# UniParc source inventory and permanent-cache reuse

Fixtures in `test_metaclust_retrieval.py` verify that patent IPG placeholders
(N/A, NA and dash) are not nucleotide accessions, PRF/USPTO protein references
are recognized, and inactive WormBase plus patent references survive an
unsuccessful automatic mapping. The full provider inventory remains in the
receipt and unresolved reason; absence of an INSDC link is not reported as
absence of nucleotide sequence.

The ID-only entry-point fixture seeds two permanent-cache records with the
follow-up retrieval status, including one explicitly accepted source variant.
It requires both to export without calling a provider, checks zero incomplete
results, and verifies that the disagreement reason and residue evidence remain
in the output. Existing fixtures continue to test full-contig retention,
checksums, both-strand BV-BRC retrieval and multiple parent relationships.

Live source investigation recovered all eight previously unresolved UPI records.
Six have exact source relationships; two retain user-accepted differences.
Seven have full scaffold/genomic context, while one has an original L-gene
record. Protein comparisons use provider annotations; no nucleotide translation
was performed. This does not validate a general automatic patent resolver.
All 20 selected Metaclust and ID-entry-point regression tests passed. The completion receipts and checks are in `S_fiordicum_UPI_investigation_20261120`.

## SMAGs GFF metadata and exact full-contig retrieval

`tests/test_smags_metadata.py` contains four tests. A 1,001-protein fixture verifies batch lookup, exact input-ID preservation, retention of alternative contigs, duplicate annotation handling, missing-ID reporting and bounded file creation. It also verifies that a GFF feature end is never used as full contig length, and that a completed index is reused without acquisition. Additional cases reject malformed mRNA annotations and unsupported ID suffixes, interrupt an index build and resume its committed checkpoint without publishing an incomplete index, and exercise the full metadata-to-FASTA route. The latter checks the official inventory, extracts the entire exact-ID contig including flanks, rejects shortened-header substitutions, and obtains the full length from a verified sequence-cache observation.

All four tests passed. The existing 13 metadata-mapping regression tests also passed. Live validation checked the publisher's combined-archive MD5, completed the full GFF index, and mapped all four supplied AGNOSTOS Tara IDs. The main retrieval entry point recovered four complete contigs; a subsequent metadata-only call returned all four lengths from the permanent sequence cache with zero nucleotide downloads. These checks establish exact annotation and source-record relationships; no translation or global recovery guarantee is claimed. The first-day consolidated FASTA and descending-length table include the four recoveries.

## Metaclust project protein hashes and original-scaffold verification

`tests/test_metaclust_img_mapping.py` checks five behaviors. A streamed FASTA
fixture crosses chunk boundaries, preserves all accessions with the same AA
hash, and keeps case and stop symbols significant. Its source checksum failure
leaves the index incomplete. A second test supplies an identical-protein
candidate on the wrong original scaffold and requires rejection; the matching
original identifier succeeds, while a conflicting taxon fails. A third checks
that direct export selects only the requested full scaffold and that the next
request reuses its shared sequence cache. Another rejects conflicting supplied
protein sequences and unsupported identifier grammars. The final test builds
an index, queries it with a different protein carrying the same sequence, and
requires a local lookup with no second network request or retained protein FASTA.

All five fixtures passed. Test databases were created on configured VAST storage.
Live verification recovered the complete 537-nt transcript contig
`Ga0008092_10243599` for the exact 179-aa protein `Ga0008092_102435991` from
project AmaraimetP72IA01. Its official original scaffold identifier matches the
one embedded in the requested Metaclust accession. This verifies the source
relationship and full-record length; it does not involve nucleotide translation.

The 13 metadata-mapping and 12 protein-ID entry-point regression tests also passed.

## Shared retrieval cache validation

The protein-ID entry-point fixtures check preservation of distinct occurrences
on one contig, migration of older cache records, and reuse of a cached MGnify
record only when its metadata release and full-record type both match the
configured request. They also check that a full record from an older release
does not make a partial record from the current release appear complete.
Provider fixtures check that request-specific status and queue files remain
with the request and that concurrent TOPAZ inventory and mapping updates do
not overwrite unrelated entries. Test databases are created on VAST storage.

## Script layout validation

`tests/test_code_layout.py` checks that every maintained thematic Python helper
has a unique basename and exactly one registered path, that registered paths
exist, and that retired entry points are rejected. It also runs representative
command help outside the checkout and verifies the dependencies frozen for an
HMM Parquet worker. These are structural and fixture checks, not live farm or
provider tests. The retired A10 handoff's test was removed with that one-off
helper; the independent hash, sorting and restart fixtures remain.
The native hashing fixture runs the library checks in a child process that exits
before its VAST fixture directory is removed, avoiding an NFS open-file cleanup failure.

The seven-project validation streamed 12,833,854 source protein records and
retained 827,449,344 bytes of accession/hash SQLite indexes, instead of the
1,542,536,985-byte protein FASTAs. Full transcript contigs were retrieved for
AmaraimetP72IA01 (537 nt), SwirhirootsSR2 (702 nt), SwirhirootsSR3 (353 nt), and
SwirhisoilCB2 (7,372 nt). All three DeepDOM inputs remain absent from their
checked annotated protein files. Independent publisher Metaclust records confirm
those three supplied AA sequences exactly. This is a release/source discrepancy,
not evidence that the original proteins or nucleotides never existed.

A separate DIAMOND ultra-sensitive experiment streamed all 1,239,557
Dee2metaT_5 proteins against the supplied 78-aa protein as the single reference,
with E-value ≤10 and no coverage cutoff. It returned 25 hits in 100.75 seconds.
The strongest, Ga0073956_108926191, has 39.3% identity over 61 residues, bit score
53.9 and E-value 2.05e-14; it covers 78.2% of the supplied fragment and 8.3% of
the 733-aa project protein. E-values use a one-protein reference database and
are not directly comparable to the full DeepClust search. Similarity hits were
not inserted into the verified protein/scaffold map. DIAMOND 2.1.0 requires
`--query -` for this stdin stream; `/dev/stdin` failed a tiny positive control.
The complete source stream passed its published size/MD5 check. No full protein
FASTA was retained.
# GLink protein–nucleotide mapping validation

The GLink adapter was checked with a live batch containing protein GI
`745698811` (`AJD19984.1`) and an unlinked GI. The service returned nucleotide
GI `745698810`, with protein positions 0–301 and nucleotide positions 0–905
as supplied by GLink; an independent nucleotide accession lookup returned
`KP004229.1`. The unlinked GI was omitted from the successful linkset response.
This validates the service request and response parser, not the entire BFVD
ID-to-GLink-to-ID pipeline or its performance at scale.
## Raw HMMER and multi-model Parquet streaming fixture

Automated fixtures exercise an unmodified `hmmsearch --tblout` row, including a
multiword target description, against a two-member Parquet cluster. The expected
and observed behavior is preservation of the protein target, model, description,
and both original member IDs. A separate two-model HMMER 3.4 fixture builds a
shared cluster plan, streams both members independently for each model using
`-E 0.01 --domE 0.01 -Z 8 --domZ 8`, checks the member and filter counts across
passes, and verifies the merged model names and cluster-member count. Both
fixtures passed on 2026-12-07. These are small synthetic checks, not proof of
whole-database performance, biological accuracy, or a completed production run.

## HMM post-merge cleanup fixture

Two automated fixtures exercise the cleanup with one synthetic shard. The
successful fixture verifies that the merged result and shard hashes are checked,
that raw hit and domain data remain readable in consolidated gzip archives,
that shard tables and a recognized temporary file are removed, and that logs and
completion receipts remain. Repeating cleanup is safe. The failure fixture
corrupts a final result and verifies that no shard or temporary input is deleted.
Both fixtures passed on 2026-12-07. They do not establish the runtime or storage
requirements for a full-scale cleanup.
The broader layout suite also ran; one check failed because ten unrelated,
already-present helper files are not registered in the checkout's layout map.

## LOGAN indexed cluster retrieval fixture

A synthetic, mocked HTTP fixture exercises a two-member cluster in compressed
membership and FASTA frames, including the publisher's end-of-file index
sentinel. It verifies the recovered membership, sequence output and completion
receipt. This fixture tests the retrieval mechanics on a small example; it does
not establish completeness or performance for the live LOGAN data.
