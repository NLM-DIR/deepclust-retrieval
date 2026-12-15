# TOPAZ: procedure and investigation memo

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

Conditional local-assembly adapter; bulk source discovery and mapping metadata not implemented.

## Local implementation and cache

Use the explicitly configured shared `${TOPAZ_CACHE}` for source inventories,
annotations and verified mappings. Keep each request's scan receipt in its
configured search output. Concurrent mapping updates merge under a cache lock;
inventory updates merge under their own lock, and annotation downloads use
per-source-file locks. No links are created in caches.

Scripts:
- `scripts/deepclust/providers/catalogues/retrieve_topaz_contigs.py`

Legacy run source key: `topaz`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

With --fasta, strip TOPAZ_ and the terminal _gene… suffix using the existing parser, then require an exact source FASTA header. Use a verified explicit mapping TSV for any other grammar.

Use the shared `catalogue/osf_mag_files.json` inventory and
`mappings/protein_contigs.json` annotation relationships to locate each MAG
and original OSF FASTA. Retain compressed genome FASTA files under
`assemblies/`, named for the source MAG; validate size and the published MD5
and SHA-256 before use. Stream each gzip and require the exact GFF scaffold ID,
then preserve the original full sequence and mapping evidence in the common
`protein_nucleotide.sqlite` cache with provider `topaz`. Do not create
search-specific cache directories, retain decompressed genomes, or create links.
The five NAX1_E003, SAD1_E032, SAS1_E004, SPS1_E025 and SPS1_E047 genomes were
verified this way; all five requested contigs were present. These observations
establish the stated GFF-to-scaffold relationships, not AA translation validation.

## Verified investigation, failures and limits

Accession family: `TOPAZ_…`.

Official OSF inventories and the selected original assembly are cached under `${TOPAZ_CACHE}`. Do not infer complete batch support from the existence of a wrapper script. Keep source assembly/release and record kind explicit.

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


## Verified public TOPAZ access and exact parent mapping (2026-11-07)

Original author repository AlexanderLabWHOI/EukHeist documents OSF nodes
gm564 (parent), c9hj5 (eukaryotes), n3v2c (prokaryotes). The parent node
has no direct files; this does not mean the child datasets are empty. Public
OSF v2 file APIs return200 without credentials. Eukaryotic folder
61255aa787c8f1036cb1081f contains989 entries; follow links.next pagination.
Prokaryotic folder61255d26d2109703566b09e6 provides individual fna.gz files.
A ranged download of one prokaryotic fna.gz returned206 and gzip magic.
The eukaryotic MAG folders provide original fna.gz, faa.gz, nr.gff3.gz,
all.gff3.gz and masking/taxonomy files. Follow observed relationships.files
links and links.download, not guessed file URLs. Cache complete inventory,
checksums and provenance in ${TOPAZ_CACHE}.

The official README maps regionIO + depthD + size20-180(3) to IOD3.
There are14 eukaryotic IOD3 MAG folders. Searching their original nr.gff3.gz
found BOTH requested full contig IDs and exact gene IDs in TOPAZ_IOD3_E010:
IO-all-DCM-20-180-00_k123_9498713_gene3172 and
IO-all-DCM-20-180-00_k123_11220781_gene356. This is exact annotation mapping,
not sequence-based remapping to another assembly. Receipts in catalogue/
IOD3_exact_contig_matches.json and TOPAZ_IOD3_E010.json. Download the paired
original FNA/FAA, verify expected file sizes and gzip integrity, then compare
exact protein IDs/AA sequences with the input. The existing retrieval wrapper
can extract full contigs with explicit --root, --fasta and --retry-unresolved.
A repository catalogue being accessible is distinct from a general automatic
resolver: source selection and release reconciliation remain necessary for new
identifiers. Earlier 'no verified provider URL' statements are superseded by
this dated investigation.


TOPAZ retrieval completion2026-11-07: both original FAA records matched the
DeepClust input sequences (terminal stop normalized). Wrapper with explicit
--fasta ${TOPAZ_CACHE}/assemblies/TOPAZ_IOD3_E010.fna.gz
and --retry-unresolved completed2/2 proteins,2full contigs:9498713=7854nt,
11220781=3688nt. Per-input mappings and full_contigs.fna exported in the run
topaz directory. Original FNA/FAA sizes, gzip integrity and SHA256 verified;
receipt catalogue/TOPAZ_IOD3_E010.validation.json. No homologous assembly was
substituted. Access and this exact mapping are proven, while automated global
MAG discovery is not yet implemented for all future TOPAZ inputs.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.

## Nucleotide cache storage

The retrieval command accepts the configured assembly path. A missing assembly under assemblies/ is restored from its exact saved OSF inventory entry. Verify the original size and SHA-256, then publish BGZF and use its logical-offset index.
