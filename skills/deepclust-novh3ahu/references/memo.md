# NOVH3AHU: procedure and investigation memo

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

## First rule: user decisions and database storage

The user explicitly requires: **Never decide anything without asking. Never guess.**
Follow choices already authorized; ask before any unspecified choice or change.
**Never create, build, stage, copy or benchmark a database in `/tmp` or another
system temporary directory.** A database is not temporary because it is being
built or tested. Use the explicitly configured VAST location. Ask before choosing
any other non-temporary location. This applies to database files and indexes of
any size. Configure database-test temporary paths explicitly on VAST as well.
Do not use a local-scratch database for a VAST performance comparison.

## Batch-first requirement

Implement and validate for thousands of proteins/scaffolds, not just individual
examples. Group requests by provider and assembly, deduplicate scaffold retrieval,
reuse persistent caches, bound concurrency and preserve per-item progress/errors.
Follow the shared batch-first contract and measure end-to-end batch performance.


## Cache naming: check before creating directories

Cache paths must be shared by provider and data type, never named after a search
day, query, model or batch. Put request-specific artifacts in the configured
search output, not the persistent cache. Follow the [cache directory naming
rule](../../deepclust-retrieval/references/batch-protocol.md#cache-directory-names) before creating or moving a directory.

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

Requires explicit source genome/contig mapping; no automatic all-release resolver.

## Local implementation and cache

Cache: `Example per-search state and assets: ${SEARCH_OUTPUT}/nucleotide_by_db/novh3ahu/`.

Scripts:
- `scripts/deepclust/providers/novelfams/retrieve_novh3ahu_contigs.py`

Legacy run source key: `novh3ahu`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

Resolve the embedded UHGG/GMGB source genome using official release metadata, then require a verified protein-to-contig mapping and the original full assembly FASTA. Current wrapper accepts supplied mappings; it does not discover every source automatically.

## Verified investigation, failures and limits

Accession family: `NOVH3AHU_…`.

Selected official NovelFams metadata are cached under `${NOVELFAMS_CACHE}`; a global all-source gene-to-contig index is incomplete. Genome identity alone is insufficient for a contig. Preserve original source IDs and version; do not substitute a newer genome assembly or a homologous sequence.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Verified provider URLs and cached source assets are documented below; source-specific gene-to-contig coverage remains a separate question.

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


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
`${SEARCH_OUTPUT}/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; live LOGAN presence uses --verify-http; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


## Exact NovelFams API and UHGG retrieval (2026-11-07)

Public home https://novelfams.cgmlab.org/ returns200; published /downloads/
returns404. The current web API needs the complete family code NOVH3AHU,
not H3AHU. /api/info/NOVH3AHU/ returns family members and source genome IDs.
For /api/context/ and /api/seqs/, use the exact representative NAME returned
as the show_items dictionary key, URL-encoded; using a family code or another
member can return200with empty data. Never interpret such empty responses as
proof no genes exist. For this family the representative is
GMGBhq@GMBC10.064_852@GMBC10.064_852_01026@d__Bacteria|p__Firmicutes.
The API confirms all3members and their sequences;2are in this BLAST input.
Context gives per-gene coordinates and strand but OMITS source contig ID.
A genome download alone is not a verified gene-to-contig mapping.

Original UHGGv1.0 all_genomes public directory is accessible; follow actual
links from .../human-gut/v1.0/all_genomes/MGYG-HGUT-040/MGYG-HGUT-04025/
to genomes1/GUT_GENOME254156.gff.gz. This388133B GFF contains ##FASTA.
Exact ID GUT_GENOME254156_00140 maps to GUT_GENOME254156_1, coordinates
121453..122154,-strand. Full embedded contig153351nt retrieved; code11 CDS
translation matches exact input protein. No sequence search/remapping used.
map_novelfams_uhgg_gff.py accepts explicit --hits,--gff,--genome-name,
--source-url,--genetic-code11,--fasta,--mapping,--receipt. It requires unique
exact CDS IDs and exact translation before exporting full mapped contigs.
Source SHA256 and coordinates in NovelFams_cache/catalogue/
NOVH3AHU_UHGG.validation.json. Full cache root:
${NOVELFAMS_CACHE}. Wrapper with explicit mapping
and FASTA completed1protein/1contig; GMGB protein remains unresolved.

GMGB source full genome download was verified200from the OFFICIAL link
https://gmgc.embl.de/api/v1.0/genome_bin/GMBC10.039_862/fasta
(2000956B FASTA,240contigs,1961302nt per provider metadata). Original IDs
have form GMBC10.039_862__k119_265. Provider API metadata links this genome
to SAMEA3663223.bin.10. NovelFams context confirms gene01682 at13783..14484
on the minus strand but omits contig. Do not infer its parent by searching
protein sequence or recreate gene prediction without user authorization.
The general GMGC API documents bulk genome_bins/unigene metadata queries.
Gene/CDS DNA endpoints are not a substitute for full source contigs.


Further GMGB investigation2026-11-07: archived author code genes_per_contig.py
reads exact source GFF IDs and emits contig-to-gene lists; neigh2json.py writes
JSON {c:contig,genes:[g,s,e,o,p]}. Thus the original mapping existed in the
analysis. The current context API transforms results and omits c. Original code
is public in Zenodo10224164 (concept DOI10209798), and primary result archive
10242439 (concept10219528) lists protein-family, structure, taxonomy and
functional outputs, not original per-genome GFFs. The published GMGC git-annex
link https://git.embl.de/coelho/GMGC10.data could not be listed via its public
GitLab API (HTTP404). A downloaded-site link or generic-directory HTTP200 may
return a normal homepage; validate actual file list rather than status alone.
Remaining required artifact: original GMBC10.039_862 annotation GFF or original
neighbor JSON retaining c. Do not mark downloaded genome as recovered parent.


## 2026-11-07: published NovelFams metadata cached

Official archive: https://zenodo.org/records/10242439 (v2, 2023-12-01).
The eight selected assets completed: 3,148,388,377 bytes,
verified against inventory size and published MD5. This supersedes earlier
statements that no bulk metadata URL/cache had been verified. The cache is
`${NOVELFAMS_CACHE}/`; `metadata_ready.json` records
immutable object paths/checksums and `catalogue/metadata_plan.json` pins selection.
Use the object path in `metadata_ready.json`; there are no named asset links.
All selected files: FESNov_families.fasta.tar.gz,
FESNov_families.trees.tar.gz, FESNov_fams_stats.tab,
genome2taxonomy.r202.tab, pLDDT_values.tab,
FESNov_fams_funct_hab_info.json.gz, plasflow.json.gz, seeker.json.gz.
The HMM and PDB bundles were not requested. The helper is
`scripts/deepclust/providers/novelfams/novelfams_metadata.py`; supply --cache, --inventory,
--record, --workers and every --files name explicitly. It reuses the shared
ProjectCache integrity/resume machinery and per-thread SQLite connections.

This is a genome-derived protein-family resource, not a protein-level assembly
like SRC/MERC. The selected Zenodo assets do not supply the complete original
nucleotide/genome/GFF archive. The advertised website Downloads page returned
404. Source assembly plus official native gene-to-contig mapping remains required.
Family FAA headers retain source@genome@native_gene@taxonomy, not contig IDs.
The inspected NOV2M07A FAA has GEM gene 3300013902_6_00463 and an exact matching
31-aa input sequence; that identity does not establish its source contig.
NOVH3AHU contains the documented UHGG and GMGB native identifiers. The UHGG
original embedded GFF resolves a full 153,351-nt contig; the current GMGB and
GEM parent-contig relationships remain unresolved. Do not sequence-remap to
newer genomes or treat a downloaded genome as a completed gene mapping.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
