# MetaEuk: procedure and investigation memo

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

Original 2019_11 Tara contig downloader and exact target-ID extractor implemented; acquisition status must be checked.

## Local implementation and cache

Cache: `Per-search state and assets: ${SEARCH_OUTPUT}/nucleotide_by_db/metaeuk/`.

Scripts:
- `scripts/deepclust/providers/metaeuk/retrieve_metaeuk_contigs.py`

Legacy run source key: `metaeuk`.

## Reusable procedure

The current local-FASTA parser recognizes contigs shaped like SRR/ERR/DRR followed by _k<number>_<number>. Match the entire resulting header against the original assembly. Other ID grammars require verified mapping TSV, not guessed suffix trimming.

## Verified investigation, failures and limits

Accession family: `MetaEuk_…`.

No universal release downloader/index was implemented. Supply --fasta with the correct original assembly or --mapping. Sample identity alone does not identify the assembly version. Do not claim all MetaEuk proteins are covered by the tested parser.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://github.com/soedinglab/metaeuk

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## Original MetaEuk Tara contig recovery: 2026-11-06

The publisher provides the original full target contigs in its2019_11 release:
https://wwwuser.gwdguser.de/~compbiol/metaeuk/2019_11/
File `assembled_Tara_5kb_EukRep_contigs.fas.gz`,3540601826bytes, published MD5
`346c2fe84464615af0d113f271bffe44` (MD5SUMS in the same directory). The public site
identifies these as Tara contigs over5kb classified as eukaryotic and used for the
MetaEuk manuscript. A ranged probe returned actual FASTA header
`ERR868459_k119_1314194`, confirming the exact target ID grammar.

New helper `scripts/deepclust/providers/metaeuk/metaeuk_source_contigs.py`:

```bash
python3 scripts/deepclust/providers/metaeuk/metaeuk_source_contigs.py --root /path/to/prepared/nucleotide_by_db
```

Default permanent cache is `${METAEUK_CACHE}/`.
It verifies the original gzip's full size/MD5, stores immutable content through
ProjectCache, streams the complete gzip, matches exact target FASTA IDs, and
exports complete scaffolds. It preserves per-source state and all original
BLAST/protein columns in `hits_with_nucleotides.tsv`. The input's reference protein
prefix may itself contain an ERR accession: parse the target `ERR..._k..._...`
immediately before `_[+-]|`, not the first ERR anywhere in the ID. Some proteins
share target contigs; deduplicate FASTA while retaining all hit rows.

The example acquisition and exact original-contig extraction completed. Worker
receipts and final per-run state record the completed result; obsolete download
progress checkpoints are not current status. No replacement assembly or
alignment was used. A fixture verified reference-vs-target accession parsing,
complete contig length rather than gene interval, and preservation of BLAST fields.
Provider range resume is supported by the shared fetch helper; an interrupted job
can rerun with the same cache to continue the validated source version.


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


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
