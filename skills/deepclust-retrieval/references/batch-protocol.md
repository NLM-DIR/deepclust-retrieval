# Shared batch retrieval contract

## Explicit actions; no silent changes

The user explicitly requires: **“nothing silent - everything should be explicit.”**
Before acting, state the concrete change, affected files/data/paths and reason.
Use authorization already given; ask before an unspecified choice or any new
proposal, scope, method, parameter, storage location, deletion or fallback.
Announcing a proposal is not approval. Pass inputs, cache/output paths and
settings explicitly; if required configuration is missing, report it rather
than silently selecting a location or behavior. Explain failures and any change
in approach. Afterward, report what actually changed, the checks performed and
what remains unresolved. Never claim a fix based only on updated documentation.

## Confirm proposals before changing the task

**Do not invent requirements or change the user's instructions. Any new proposal
must receive the user's explicit confirmation before implementation. A proposal
is not authorization.** Execute the already authorized scope as stated. Ask
before changing its method, parameters, filtering, data selection or outputs;
do not describe an assistant choice as something the user requested.

## Protein IDs remain unchanged

The user explicitly instructed: **“proteinID never changing”**. Preserve the
exact supplied protein ID across caches, current lookups and historical mapping
files. Match the same ID directly; do not infer renamed IDs, invent an old-to-new
map, or substitute another accession. “Old mapping” means an older mapping file
for the same protein IDs, not an identifier conversion. Identify the actual
file and provider before using it; do not apply an MGnify map to IMG IDs. A
missing mapping does not establish that a protein ID changed or was deleted.

## First rule: user decisions and database storage

The user explicitly requires: **Never decide anything without asking. Never guess.**
Follow choices already authorized; ask before any unspecified choice or change.
**Never create, build, stage, copy or benchmark a database in `/tmp` or another
system temporary directory.** A database is not temporary because it is being
built or tested. Use the explicitly configured VAST location. Ask before choosing
any other non-temporary location. This applies to database files and indexes of
any size. Configure database-test temporary paths explicitly on VAST as well.
Do not use a local-scratch database for a VAST performance comparison.

## Cache directory names

The user requires no symbolic links or hard links in caches. Update consumers to use the
actual location when relocating data; do not add compatibility links.

Before creating a cache path, check its name and scope against this rule.
Persistent caches are shared by database/provider and data type, never by a
particular search, query, model, batch, experiment, or relative day. Do not create
cache directories named `first_day`, `second_day`, `today`, or their variants.
Use stable directories such as `catalogue/`, `annotations/`, `mappings/`,
`sequences/`, `project_protein_hashes/`, and `logs/` under the configured provider
cache. Provider project IDs and genuine source-release identifiers may identify
source assets; an analysis date must not masquerade as a database release.

Store shared mappings and inventories in these common locations and reuse them
across requests. Put request-specific input lists, plans, reports, diagnostic
logs and temporary analysis outputs in the explicitly configured search/output
location, outside the persistent provider cache. Operational cache-maintenance
logs may use stable names under the shared `logs/` directory. Keep executable
procedures in the repository, not embedded in a cache directory.

Example: TOPAZ MAG inventories belong in `TOPAZ_cache/catalogue/osf_mag_files.json`;
request-specific inventory configurations, scan receipts and logs belong in the
configured search output. Before moving existing cache data, update its readers
and writers safely, preserve the data, and avoid unnecessary re-downloads.

## One-time work and reusable tooling

Ask before turning a one-time task into reusable tooling. Use a one-time procedure unless reusable code is explicitly requested; remove disposable code after the requested result is verified when instructed.

## NCBI SGE search defaults and discovery

The shell-only representative-search walkthrough uses
`config/shard-search.example.json`: default project `unified`, queue `unified`,
and parallel environment `multicore`. These NCBI defaults are external settings,
not launcher fallbacks. Preserve explicit account/task overrides. The `unified`
queue accepts project `unified` and supports `multicore`; check the live farm
before submission because access rules and availability can change.

Use `qconf -sprjl`, `qconf -sql` and `qconf -spl` to discover project, queue and
parallel-environment names. Inspect selected entries with `qconf -sprj NAME`,
`qconf -sq NAME` and `qconf -sp NAME`; inspect named access lists with
`qconf -su NAME`. Check accepted projects, access/exclusion lists, PE support
and applicable limits using `qquota -u "$USER"`. Inventory membership is not
proof of account permission, and quota headroom is not a free-slot guarantee.
These checks do not submit jobs. The repository's `docs/search-representatives.md`
explains the settings for users working without Codex; `docs/codex-onboarding.md`
directs Codex to the same configuration and checks. Keep both routes consistent.

## First requirement: efficient batch processing

The user's first implementation requirement is efficient batch processing of
thousands of protein IDs and scaffold sequences. Accept a list or stream; keep
all requested ID relationships and per-item outcomes. Group source lookups by
provider and assembly/pipeline, deduplicate sequence downloads, reuse persistent
mapping/sequence caches, use bounded concurrency and retry failed items without
repeating completed work. Avoid repeated full metadata scans and repeated assembly
acquisition. Single-protein success does not demonstrate batch readiness.

Benchmark end-to-end mapping and retrieval separately using realistic batches,
including one-to-many mappings. Report index opening, lookup, source-data reads,
network acquisition, cache reuse, memory and storage separately. Keep limits and
paths in explicit external configuration. Any new index must contain the data
needed to avoid inefficient downstream rereads; a covering index with the fields
authorized by the user is permitted after storage review. Preserve source/release
identity and all distinct protein-to-scaffold relationships. A mapping benchmark
is not a nucleotide-download benchmark. Test failure isolation and resume, document
the tests, and update the validation PDF as required below.



## Storage review before large operations

The user requires a storage-consumption review before every large download,
extraction, cache build, index, sort or derived-data export. Inspect existing
copies and consumers first. Record expected additional retained bytes, temporary
and spill bytes, peak simultaneous disk use, free space, file counts and retention
in the run plan/receipt. Distinguish estimates, configured ceilings and actual
allocation. Do not launch a large operation with an unexamined storage plan.

Reuse existing source files and compatible global indexes. Prefer streaming
decompression and retain compressed sources; do not materialize a whole FASTA
merely to feed another tool when it can be streamed. Index only the requested
lookup keys plus the minimum locator needed to reach existing records. Do not
duplicate sequences or metadata fields for convenience. Check the source format's
existing offsets and indexes before designing another index. Benchmark a bounded
pilot and extrapolate storage before full-scale execution; disclose uncertainty.
An unspecified tradeoff that materially increases retained storage needs the
user's decision under the existing decision rule.

Bound temporary disk and file growth, monitor actual usage, and stop a producer
whose growth materially exceeds the plan. Remove only owned temporary data after
validated publication and within the user's authorized cleanup scope. Existing
user data and reusable caches require explicit deletion authorization. Record
what was retained and reclaimed. The separate requirement to ask before creating
thousands of files still applies across all workers and stages.

## Connection and failure diagnosis

Check the intended live access route first, including authentication response
content. Follow the connection-check rule in the skill; distinguish auth/network,
request-input, parser and genuine no-match failures. For IMG/MER session renewal,
provide https://img.jgi.doe.gov/cgi-bin/mer/main.cgi; for the independent Data
Portal token, provide https://data.jgi.doe.gov/. Do not treat HTTP 200 or a public
metadata response as proof of a valid authenticated scaffold session.

## Cache misses require source lookup

Follow the cache-miss rule in the retrieval skill: continue to the documented
source access scripts when requested mappings, records or lengths are missing
locally. Report a verified source result or actual remote/discovery blocker,
not a cache miss as the final outcome. Save verified new data in common caches.

Select retrieval inputs using the user's stated search rule. For the current
SRC LOGAN batch, a protein qualifies when its own E-value is strictly < 0.01
in either the member-refined representative results or the fresh full search.
Use search_union; do not require both sources. Old cluster-expanded tables may
supply AA but are not eligibility lists. Never transfer a representative's HSP
significance to every member. Save the selection rule, evidence and audit.

Current instructions, reviewed 2026-11-09. Use the canonical checkout for code;
older deployment paths in saved execution receipts remain provenance only.
Numerical results and measured validation limits are maintained in the one
`data/project-evidence.json` file and the canonical report.

- Export complete source nucleotide records, not CDS slices or backtranslations.
  Distinguish genomic scaffolds, processed assembly contigs, viral records,
  excised viral regions, transcripts and original reads.
- Preserve every input BLAST column, accession, cluster ID, supplied amino-acid
  sequence, duplicate row and supported one-to-many link. Deduplicate FASTA
  records while retaining all input/mapping rows.
- Follow exact official identifiers and source versions. A sample, genome or
  assembly ID alone does not identify a contig. Missing metadata, inaccessible
  files and biological absence are different outcomes.
- Source-protein equality, nucleotide integrity and translated-CDS validation
  are different claims. Do not perform translation validation unless requested.
- Similarity remapping requires task-specific authorization and stays labeled
  candidate evidence. The authorized SRC/MERC and HMP trials do not become
  original parent mappings automatically or authorize substitutions elsewhere.
- Query persistent caches first. Pin release/file IDs, source URLs, size,
  publisher checksums and local hashes. Reuse completed compatible indexes;
  do not infer readiness from a script's existence or sparse file size.
- Use explicit job inputs, IDs, cache/output paths, executable paths and private
  credential-file paths. Generic runtime/release settings belong in external
  configuration. Consult current --help rather than historical bare commands.
- Long jobs run detached with logs and launch records. Preserve verified
  source identity, committed ranges, file locks and successful results on resume.
  Validate every shard/child completion; process exit alone is insufficient.
- Separate file discovery, provider acceptance/restoration, transfer, indexing
  and extraction. A local queue, valid token, archived-file banner or successful
  unrelated Globus transfer does not establish a registered JGI request.
- Credentials stay in protected external files, never Git, reports or logs.
  Do not send external emails or support messages without authorization.

## Permanent mapping results

All verified protein-to-nucleotide relationships are persistent provider data.
Their authoritative copy belongs in common cache directories, independent of a
BLAST batch or temporary output. Preserve every verified result before cache
checks or contig deduplication, with provider IDs, source/version, record kind,
validation scope and one-to-many relationships. Batch exports and receipts are
derivatives. For IMG/M and selected IMG/VR exports, use
`IMG_cache/protein_contig_mappings.sqlite` as documented in the IMG memo.

## Current cache policies

**IMG:** reuse retained source project bundles, annotation/assembly pairs,
verified full-contig exports and common sequence objects. For the current explicitly requested direct workflow,
use `run_img_mapped_downloads.py`: ten full scaffolds per HTTP request and three
parallel requests, with no cart reads or mutations. Reuse the common sequence
cache; keep input/mapping fingerprints and missing-FASTA outcomes. Cart-loading and cleanup code has been removed. Validate full IDs/lengths and
durable common-cache objects before advancing the next checkpoint batch. Retain source files and
contig byte locations; do not create all-project gene indexes. The downstream
search is TBLASTN against full contigs. Do not delete local IMG cache contents
to address JGI staging failures.

**LOGAN and authorized HMP assembly searches:** retain validated BLAST databases
and provenance; stream construction without a decompressed full assembly FASTA.
After successful construction/validation, delete owned temporary compressed
inputs or the specifically named source authorized for removal. Extract full
matching records from the database with blastdbcmd. Selected result FASTAs are
outputs, not a retained whole-assembly cache.

**AGNOSTOS full release:** retain inspected metadata and any verified nucleotide
components according to the external retention policy. Discard inspected bundled
protein/profile/code components only after durable retained-file publication.
Unknown components retain their raw source for review; unrelated caches are not
pruned. The completed selected release contains no original source assemblies.

## Workflow and durable state

Use [the current workflow](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md)
and the matching source skill. Source wrappers generally consume prepared
nucleotide_by_db/<source>/hits.tsv and proteins.tsv; they are not all arbitrary
raw-BLAST parsers. The cache-only IMG and IMG/VR tools accept explicit accession
lists or configured BLAST columns. Provide a verified --mapping or --fasta only
when its source relationship is established.

Completion reports state requested/found proteins, occurrence links, unique
nucleotide records and unresolved reasons separately. Keep every provider's
validation/occurrence scope explicit. Update its memo after verified discoveries,
failures or procedure changes, and synchronize repository and installed copies.

## Representative hit scores and expanded cluster members

Original BLAST/DIAMOND columns in a cluster-expanded row describe the searched
subject representative, not an independently aligned cluster member. Preserve
the original columns as requested, but never interpret representative coordinates,
E-values or functional annotations as a verified direct hit to every member.
Check member coverage of the representative's aligned region when investigating
a suspicious expanded member.

Example checked 2026-11-10: `Ga0066906_132985971` (103 aa) belongs to
`Mgnify_MGYP000967422081` (137 members; 333-aa representative). The fragment
aligns to representative positions 17–119, whereas the original terminase query
hit positions 141–203. These intervals do not overlap. IMG annotates the fragment
as a short-chain alcohol dehydrogenase, with COG4221 and PF00106. The full
138-sequence alignment including query XPO98011.1 is retained in the repository
at `alignments/Ga0066906_132985971.with_query.aligned.faa`; evidence is in the
consolidated JSON. No nucleotide translation was performed.

MAFFT drops terminal stop symbols under its ordinary protein mode in this test.
Use `--anysymbol` to preserve the supplied symbols, and verify that removing
alignment gaps reconstructs every complete input sequence. Add the full query
to an existing cluster alignment with `--add`; verify that removal of newly
inserted all-cluster-gap columns recovers the original cluster alignment.
An aligner's placement of an unrelated query is not itself evidence of homology.

## Search report schema and explicit source gaps

All new DIAMOND shard searches include the standard twelve fields plus qlen,
slen, qcovhsp and scovhsp. Preserve all hits under the requested search settings;
coverage values are output, not an added selection threshold. Declare the schema
in the run manifest and pass that manifest explicitly during cluster expansion
so appended fields survive. Expanded rows retain representative-HSP coverage.
For IMG's exact per-scaffold missing-FASTA messages, persist the common missing
list and valid full DNA before checkpoint advancement and authorized cart
cleanup. Count missing records separately from recovered sequences.

## Reported end-to-end scheme

The canonical PDF begins with the query/search/cluster-expansion/retrieval and
linked-FASTA scheme plus all provider/cache routes and physical cache roots.
Its editable source is `docs/project-report.md`; Graphviz sources, PNG and SVG
artifacts are retained under `figures/`. Keep the scheme current with actual
entrypoints, release scope, resolver gaps and persistent cache roles. A cache
inventory is not a completeness claim; run-based assets remain labeled as such.
Final protein/nucleotide FASTAs require an explicit ID relationship manifest;
the `scripts/deepclust/retrieval/retrieve_nucleotides.py` now exports a consolidated nucleotide FASTA
and ID relationship table from a mixed protein-ID list. It preserves duplicates,
one-to-many mappings and typed unresolved/partial results. Its persistent
protein_nucleotide.sqlite stores verified records independently of job outputs.
The command needs external provider configuration and source assets; it does not
invent missing official links or provide AA/HSP information absent from the input.
Independent providers may run concurrently. NR uses public interfaces for external
users; configured IMG/VR indexes augment IMG/M. Viral regions and original reads
are retained as typed records and do not count as full original scaffolds. No
translation is performed. See docs/workflow.md for capabilities and limitations.


## Metadata-only parent mapping

The root entry point's `--mapping-only` mode uses one permanent
`protein_metadata.sqlite` database plus consolidated report/log files. It preserves
duplicate inputs, multiple parents, taxon/assembly context and typed incomplete
results. Repeating a compatible request skips complete positives and retries
incomplete results. Source metadata remains authoritative; no translation or
nucleotide download is part of this mode. See `docs/workflow.md` for the four
implemented adapter families and their limits. A larger-batch fixture exercises
thousands of IDs without creating files per protein; live validation is narrower.


## Test documentation and PDF updates

User requirement: whenever project tests are added or materially changed, update
`docs/img-retrieval-validation.md` and rebuild `reports/img-retrieval-validation.pdf`
in the same change. Describe the fixture/input, behavior checked, expected result,
observed outcome, and limits of the validation. Distinguish automated fixtures,
live provider checks and performance measurements. Record executed checks and
fingerprints in `data/project-evidence.json`; do not claim an unrun check passed.
Review the rendered PDF for readable tables, clipping and obsolete statements,
and commit/push the test code, documentation and PDF together. Update the relevant
provider memo and synchronize installed skills. If the change also affects the
main report, rebuild its affected topic PDFs and master directory. Keep transient
job IDs and machine-specific run paths out of reusable test descriptions.

## Seeded versus exhaustive short-query DIAMOND checks

A no-ranking ultra-sensitive search is still seeded. When expanded-member --swipe results are absent from a full scan, verify exact full-volume sequence identity before diagnosing search heuristics. The I_unifasciatus_EVE case reproduced two misses in a two-protein database and recovered them with a five-position seed on their complete original volumes. The single short seed also lost eight other hits; always compare both additions and losses. DIAMOND requires uniform seed weight and cannot combine the default seven-position and custom five-position patterns directly. Do not replace production settings or patch a full result based on recovery of selected targets. Keep custom-seed trials and their scope explicit in the DIAMOND PDF and consolidated evidence.


Follow-up on the same two short-query source shards: 60 derived weight-five patterns retained all 49 original hits and gained both targets, with identical shared HSP rows. Runtime was 20.7 and 25.6 minutes. This bounded result does not justify silently changing production settings or patching the full result.
