# IMG/VR: current cache and resolver procedure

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

Reviewed 2026-11-09. The selected corrected v4.1 release assets, complete protein
membership index and nucleotide index are cached. The former metadata-only /
resolver-incomplete description is obsolete. Completion of this catalogue does
not imply that every original host assembly is included.

Cache: `${IMG_VR_CACHE}`.
Pin release folder `IMG_VR_2022-12-19_7`; do not substitute a different homepage
date label. `img_vr_cache.py` inventories and verifies selected assets;
`count_imgvr_membership.py` builds the complete protein-header membership index;
`imgvr_nucleotide_index.py` builds BGZF/FAI/GZI and the nucleotide catalogue;
`imgvr_cached_contigs.py` performs offline batch joins and full-record extraction.
Full commands, readiness checks, resume rules, ambiguity handling and outputs:
[batch cache reference](batch-cache.md).

## Source acquisition

Public inventory: https://files.jgi.doe.gov/search/?datasets=Custom_MPI-IMG_VR&api_version=2&x=50
Follow pagination; 50 is the maximum tested page size. Use the current inventory
file ID and top-hit identifier in authenticated grouped POST `/download_files/`.
Single-file GET returned 404 even though grouped POST returned verified ZIP
members; a GET 404 alone is not catalogue absence. Validate original size and MD5,
reject ambiguous/unsafe ZIP members and publish content-addressed objects.
Interrupted streamed POST ZIPs restart; byte-range POST resume is not implemented.
Keep selected source assets and ready receipts. Reload credentials from a private
file, never from a documented literal token.

## Exact membership and genomic context

Normalize the `_JGI_` and optional Aquatic/NON_Aquatic provenance prefix, then
join original IMG gene IDs from official corrected protein headers to UViGs.
No explicit IMG/VR prefix in DeepClust is required. Generic GPD `uvig` names are
not evidence of IMG/VR membership. Retain multiple memberships and taxon ambiguity
rather than silently choosing one.

`whole` in sequence metadata denotes an entire original scaffold. Provirus
coordinates denote only a viral region; giant-virus catalogue records can span
multiple FASTA records. Always label record kind. Extract whole catalogue records,
not CDS boundaries. Exact identifier joins do not constitute amino-acid or
translation validation; run neither unless separately requested.

For a region-only record, use metadata Taxon_oid/Scaffold_oid to resolve the
source IMG project, obtain its original full FNA and exact scaffold, and update
the source-context output. The selected parent-project acquisition batch covers
21 projects, not every project referenced by the entire IMG/VR catalogue.
Some parents remain archived with JGI staging failures; do not redownload the
already complete IMG/VR release as a purported fix for missing host context.
Official source: https://genome.jgi.doe.gov/portal/IMG_VR/IMG_VR.home.html

## Evidence and maintenance

Current counts, dated provider failures and result fingerprints belong in the
single `data/project-evidence.json` and `docs/project-report.md`, rather than in
appended progress logs here. Preserve historical receipts; replace obsolete
operational instructions when policy or implementation changes.
Use explicit input, cache, output and executable paths. Runtime and source-release
settings live in external configuration. Never store tokens in documentation.
Canonical workflow: https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md


## Mixed-ID entry point

`scripts/deepclust/retrieval/retrieve_nucleotides.py` accepts `providers.jgi.imgvr` with explicit completed
protein/nucleotide index paths, release, samtools and resources. The existing
cache resolver runs before configured IMG/M retrieval. Only exact unambiguous
exports enter the combined sequence cache. Whole original viral records can be
imported into IMG/M caches; proviral regions retain their context type and stay
in the incomplete-context list unless a full parent is recovered. Index/release
acquisition remains a separate setup operation. No translation is performed.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
