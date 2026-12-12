# Access-layer review

Reviewed November 13, 2026. This is a review of the current repository routes,
configuration and cache contracts, not a new live availability test of every
provider. Recent live IMG checks and execution receipts are recorded separately
in `data/project-evidence.json`. Provider totals remain in the canonical report;
this review does not maintain a second statistics table.

## Nucleotide sequence storage

Shared FASTA caches use BGZF. HTSlib's `bgzip` must be on PATH. Exports in a
search directory can be plain FASTA. NCBI sequences are retrieved directly.
IMG and MGV keep the provider's source MD5 and version key. Their files table
records the size, SHA-256 and path of the stored object. Existing sequence
offsets remain valid across BGZF conversion through the accompanying GZI
index. Individual IMG scaffold checksums cover the decoded FASTA record.

MGV `prepare` reacquires an evicted catalogue and reuses its protein metadata.
The TOPAZ retrieval script resolves a missing assembly at its configured cache
path using the exact filename in the saved OSF inventory. It checks the
download size and SHA-256 before publishing BGZF. AGNOSTOS preserves the
provider's checksum and transfer size separately from the BGZF size.


## Entry points and the actual retrieval contract

`scripts/deepclust/retrieval/retrieve_nucleotides.py` accepts one protein ID per line, classifies its provider,
checks the consolidated SQLite cache, prepares missing IDs, and runs providers
with bounded concurrency. Its `--plan` mode shows routing and missing settings
without downloading. It validates recovered nucleotide IDs, lengths and hashes,
then exports one-to-many links, full FASTA and unresolved reasons. Duplicate
input rows remain represented. `config/protein-id-retrieval.example.json` holds
provider options; source releases and runtime defaults have separate JSON files.

The universal public NR route intentionally differs from the NIH deployment:
`launch_nucleotide_jobs.py --nr-config ...` selects `nr_internal_id.py`, with
public IPG mapping, internal mapping, union of both, internal sequence retrieval and
public fallback retrieval. The launcher validates exact accession-list coverage.
IMG in both dispatchers uses `retrieve_img_batch.py`, not the generic legacy
project-only branch in `nucleotide_common.Runner.resolve`.

The universal ID-only command does not automatically enable every specialized
recovery method. SRC/MERC LOGAN searches, SAUTE, HMP similarity searches, TOPAZ
source-asset discovery and several NovelFams/Metaclust metadata bridges still
require their dedicated procedures or explicit mappings. Returning an unresolved
reason for those IDs is different from having executed every available route.

A protein with one verified nucleotide result is not necessarily exhaustively
resolved. Cache availability, provider metadata coverage, occurrence enumeration,
full-record recovery and sequence-comparison validation are separate states.
Translation is not an automatic requirement; perform it only when requested.

## Provider access and opportunities

| Provider | Current identity and acquisition route | Cache, authentication and limits | Improvement or remaining dependency |
|---|---|---|---|
| NR | Public IPG first (with coded_by/ELink evidence), then version-specific internal WP links; retain the union. Fetch full records directly from internal ID2, then public nuccore if needed; do not use a persistent nucleotide sequence cache. | Shared public-request pacing; exact versions, nucleotide integrity and all source observations preserved. Suppressed records can retain usable internal links. | Internal mapping supports WP accessions. Source errors make the census incomplete; old production counts were not recomputed by this code update. Public-only operation must be explicit. |
| IMG/M | Exact native protein ID → [local JGI protein Parquet](img-local-metadata.md) → taxon, original scaffold and length. Outstanding records can use IMG taxon discovery and Expanded Gene List / paginated JSON. Reuse common mappings and both project/scaffold caches before direct selected-scaffold DNA export. | Local mapping reads Parquet without contacting JGI. Remote IMG/MER requests use private browser cookies; Data Portal OAuth is separate. No cart is populated. Names now persist independently in the common annotation table. | Keep batch mapping and export independent. Preserve unresolved taxa/empty parents. Browser sessions remain interactive credentials; no permanent unattended renewal is established. Consolidate credential activation into the repository: the deployed cURL importer is still under the older LOGAN checkout. |
| IMG/VR | Version-pinned protein membership and nucleotide-header indexes, with full-record extraction from indexed BGZF. Explicit original-host relationships may reuse IMG data. | Cache-only primary resolver checks release agreement, exact native identity, taxon and contig ambiguity. Viral regions and complete catalogue records remain distinct from full original host scaffolds. | Generalize index-building/import contracts across releases; do not silently accept legacy names or promote candidate/ambiguous records to verified original parents. |
| MGnify | Two-table SQLite mapping or existing selected-occurrence cache → assembly and pipeline version → compatible analyses. Pipeline 5 uses exact-contig FASTA; older pipelines use cached processed assemblies. Exact versioned ENA contigs are an additional authoritative fallback. | Original occurrence Parquet retired; SQLite copy on VAST, full integrity/publication pending. Existing occurrence and assembly caches remain reusable. Pagination follows `links.next` and rejects cycles. Per-assembly locks prevent duplicate download/index work. Length and coordinates are checked against release metadata. | Keep release misses separate from web-service absence. The resolver enumerates metadata occurrences but stops at the first successful compatible analysis for each occurrence. Optimize shared assembly planning across proteins instead of repeatedly asking for the same analysis list. |
| AGNOSTOS | Pinned original-data metadata → source sample, genome and contig. Dedicated routes cover original Tara, GTDB and GOS assets; HMP/OSD/Malaspina depend on historical source assemblies. | Metadata archive and source objects are retained with release/checksum evidence. GOS source records can be reads. | The complete AGNOSTOS protein release does not supply all missing original nucleotide assemblies. Keep HMP/LOGAN similarity candidates outside authoritative ID mappings. Add source-manifest coverage validation before downloads. |
| MetaEuk | Encoded source scaffold ID → pinned 2019_11 Tara nucleotide catalogue. | A reusable complete catalogue index; no login in the configured route. | Use the dedicated published-catalogue adapter, not an inferred contemporary replacement assembly. Validate that the source ID grammar belongs to the selected release. |
| MGV | Official protein genome-ID convention → MGV v1.0 viral nucleotide catalogue. | Full catalogue and metadata cache. | Catalogue record recovery is not necessarily host-chromosome recovery. Preserve release and identifier-parser version with the relationship. |
| GPD | Official encoded genome identifier → GPD nucleotide catalogue. | Public catalogue downloaded/indexed once per cache. | Pin an immutable release fingerprint rather than relying on a mutable catalogue URL alone. Preserve full viral-record context type. |
| Metaclust | Explicit INSDC fields or versioned GenBank/UniParc links; specialized JGI, PATRIC and Tara bridges where provenance supports them. | Original-source metadata and relationships, with exact accession/version checks. | The universal command currently dispatches generic retrieval plus the GenBank bridge, not every specialized bridge. Make bridge selection explicit and retain historical versus current source versions. |
| TOPAZ | Original MAG assets from OSF; supplied exact mapping/GFF and full source FASTA, or the documented exact source-header convention. | Requires the correct source MAG assets; public downloads alone do not identify the original parent. | General source-MAG discovery is not automatic in the universal driver. Integrate verified asset discovery before advertising arbitrary-ID resolution. |
| SRC | No official original nucleotide parent from the protein-only assembly. Dedicated same-run LOGAN TBLASTN finds candidate contigs; SAUTE is a separate requested raw-read reconstruction. | Reuse the LOGAN BLAST DB and extract full contigs with `blastdbcmd`. Remove owned downloaded inputs only after validated DB construction, as authorized. | Universal ID retrieval currently reports the original-parent limitation; it does not silently launch LOGAN. A future explicit candidate mode needs protein FASTA, run ID, search settings and separate candidate output. |
| MERC | Same-run LOGAN presence and TBLASTN candidate workflow. | Same reusable run-level BLAST cache contract as SRC. | Keep partial sequence matches and any candidate multiplicity explicit. They do not establish the historical assembly identifier. |
| NovelFams UHGG | Selected original metadata/GFF with embedded full nucleotide FASTA; requested-ID mapping. | Zenodo asset inventory, selected filenames, bytes and published MD5 verified. | Universal dispatch needs supplied mapping/assets; it does not automatically execute the full metadata-to-GFF procedure. Earlier translation comparisons are historical checks, not a new default. |
| NovelFams GMGB | Family membership, protein and original genome assets; parent-contig assignment needs original annotation/context. | Selected release assets and provenance retained. | Downloading a genome or confirming family membership is insufficient to infer the protein's parent contig. |
| NovelFams GEM/NOV2M07A | Supplied verified mapping adapter. | Source-specific metadata and full-record inputs required. | General original-source acquisition/mapping remains unverified; expose this as a capability gap, not a provider outage. |

Source URLs and release fingerprints are in `scripts/deepclust/source_releases.json`
and the individual provider memos. Notable configured sources include MGnify
`2026_07/mgy_proteins_metadata.parquet`, AGNOSTOS archive `dbf02445-20200519`,
GTDB release86 for AGNOSTOS provenance, MetaEuk `2019_11`, and MGV
`MGV_v1.0_2021_07_08`. These are selected source identities, not claims that they
are the newest available releases.

## Concrete maintenance findings

These findings are from code inspection. Proposed changes below have not been
silently deployed as part of the annotation/HMM work.

| Priority | Evidence in code | Practical consequence | Proposed correction |
|---|---|---|---|
| High | `nucleotide_common.Runner.store` writes one `.fna` per contig, then `export` copies them into a consolidated FASTA. | A new batch can create thousands of files and duplicate sequence storage, even though the top-level cache is SQLite. | Add a preflight count/size estimate and a packed or SQLite-backed sequence store. Obtain the user's explicit file-count approval before any large-file-count run; do not mistake top-level consolidation for eliminating provider intermediates. |
| High | `retrieve_nucleotides.Cache.get` selects only by provider/protein. Release evidence may be stored, but release/configuration is not part of the lookup condition. `outcomes` is also keyed only by provider/protein. | A cache hit can reuse an older release's recovered result without evaluating the newly requested release. This is a scope ambiguity even when sequence checksums are valid. | Give relationship observations an explicit source-release identity and an explicit policy for historical versus selected-release reuse. Preserve old observations rather than overwrite them. |
| High | `Client.download` returns an existing URL-hash cache path before checking `max_bytes`; the size guard is only repeated inside the lock branch. | A supplied byte limit is not enforced on the common fast cache-hit path. | Apply the byte limit before every cache return; add a fixture for an oversized existing object. |
| Medium | `Client.request` calls `raise_for_status` then catches every `RequestException`, including nontransient HTTP errors. | A definitive 404 can incur the same delayed retries as a network failure. | Retry only configured transient statuses and transport exceptions; return definitive not-found responses promptly to the provider adapter. |
| Medium | `Client.request` and streaming `Client.download` each have their own retry loops; IMG has a separate retry wrapper. None of these inspected paths uses `Retry-After`. | Attempt counts and delays can be difficult to predict; server pacing advice can be ignored. | Use one explicit retry budget per operation, honor `Retry-After`, and log sanitized status, reason, attempt and elapsed time consistently. Preserve provider-specific authentication stops. |
| Medium | Generic HTTP objects are keyed by URL and reused on existence, with byte count but no universal source checksum/ETag revalidation policy. | Mutable URLs can remain stale; integrity guarantees differ from the stronger source-object and range-download caches. | Distinguish immutable release assets from mutable API metadata, record checksums/validators, and make refresh explicit. Do not weaken existing provider-specific verification. |
| Medium | The universal plan has specialized IMG/MGnify/AGNOSTOS/MetaEuk/Metaclust branches, but TOPAZ/NovelFams fall through to generic adapters and SRC/MERC deliberately report no original parent. | “One script for all providers” can be mistaken for automatic execution of every recovery procedure. | Publish a machine-readable capability manifest: automatic ID mapping, needs assets, candidate-only, needs authentication. Add explicit candidate dispatch rather than hidden similarity searches. |
| Medium | Some public endpoint strings remain in `nucleotide_common.py`, while releases and other URLs are in external settings. `script_config` resolves overrides through process arguments. | Configuration precedence and library use are harder to audit than ordinary CLI use. | Move remaining service bases into source settings and pass a resolved immutable configuration object to library calls. Preserve CLI compatibility. |
| Medium | Generic adapter `contigs` tables key by nucleotide ID alone; the unified sequence cache keys content by digest and stores provider context separately. | Reused contig names across assemblies can trigger conflicts in a provider batch even when both records are legitimate. | Namespace source contig IDs by release/assembly while retaining the original accession/header in exports. Keep conflicting sequences detectable. |
| Medium | Most detailed request diagnostics are provider-specific; initial IMG table errors recorded status/bytes but not enough schema detail to classify a short response afterward. | HTTP 200 can be misreported as success, or an authentication response as an unexplained parser failure. | Add sanitized response diagnostics: content type, body digest/size, recognized page/schema class and requested IDs. Keep cookies, generated session URLs and raw private pages out of Git. |

The current IMG name job now uses isolated processes because its hard request
deadline relies on a main-thread signal handler. The earlier threaded attempt
failed before HTTP; that was a local execution error, not an IMG outage. A numeric
protein returned with an empty taxon link is now skipped with an explicit reason;
other valid records in its batch are retained. Parallel successes are checkpointed
before an exhausted error pauses further work.

## Occurrence and validation semantics

- **NR:** fallback precedence finds official parent links; it is not an exhaustive
  union of coded_by, IPG and ELink. Protein sequence checking is optional when a
  sequence is supplied; the ID-only driver does not invent one.
- **MGnify:** complete selected-release metadata supplies occurrences. Pagination
  traverses analyses/downloads; one successful compatible route is enough for
  each occurrence. Missing occurrences remain explicit even when others succeed.
- **IMG/M:** the local export supplies exact native-ID relationships within its snapshot; the fallback batch table verifies requested identities and displayed parent
  links. It does not prove every historical occurrence has been enumerated.
- **IMG/VR:** release/taxon/record ambiguity checks protect exact-ID exports;
  identifier agreement alone is not a protein-translation comparison.
- **Catalogue/mapping adapters:** exact identifier/source/header relationships
  and full nucleotide integrity are validated; exhaustive official occurrences
  depend on the supplied metadata and source completeness.
- **LOGAN/HMP/SAUTE:** report sequence-search or reconstruction candidates, with
  full records and configured scores/coverage. Do not insert them as official
  historical parent mappings.

A consistent future interface should expose mapping source, release, context
kind, occurrence coverage and validation method on every output row. Preserve
full genomic scaffolds, transcripts, complete viral records, viral regions and
reads as distinct context kinds. Do not require translation as a retrieval gate
unless the user requests that validation.

## Improvement order

First address file-count preflight, cache release identity and the cache-hit
byte-limit check. Then unify retry/error telemetry and explicit occurrence
reporting. Finally integrate the currently separate verified provider routes
behind a capability manifest. Keep source-specific identity logic and candidate
classification separate even if transport/cache plumbing is shared.

This review does not authorize deleting source data, migrating cache schemas,
changing biological acceptance thresholds or enabling new similarity searches.
The currently authorized IMG annotation and X-filtered HMM jobs are independent
of these proposed access-layer changes.

Validation accompanying the review: 55 selected entry-point, configuration,
MGnify recovery, IMG/VR, NR, AGNOSTOS, Metaclust and NovelFams fixture tests
passed, with no failures or skips. This is fixture validation, not a claim of
live access to every provider.
