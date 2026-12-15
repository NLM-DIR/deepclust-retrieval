# MGV: procedure and investigation memo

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

Shared release cache and exact protein-membership lookup ready; full viral record is not necessarily the original host scaffold.

## Local implementation and cache

Cache: `${MGV_CACHE}`.

Scripts:
- `scripts/deepclust/providers/mgv/mgv_cache.py`
- `scripts/deepclust/providers/mgv/retrieve_mgv_contigs.py`

Legacy run source key: `mgv`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

1. Reuse `ready.json`; do not redownload an already verified release.
2. During first preparation, fetch README, contig/sample/host/PC metadata plus full nucleotide catalogue. An existing verified FASTA/index can be adopted with `--adopt-fasta` and `--adopt-index`.
3. Index exact protein membership from `mgv_pc_info.tsv` gene_ids. A plausible genome prefix alone is not proof that a protein belongs to this release.
4. Export full viral records from the FASTA byte index. Join sample/contig metadata and label prophages explicitly.

```bash
python3 scripts/deepclust/providers/mgv/mgv_cache.py prepare
python3 scripts/deepclust/providers/mgv/mgv_cache.py extract --accessions proteins.txt --output new_mgv_output
python3 scripts/deepclust/providers/mgv/mgv_cache.py extract --blast hits.tsv --protein-column sseqid --output new_mgv_output
```

Add `--headerless` for standard outfmt6 and `--require-original-scaffold` to reject prophage records lacking original host flanks. Use a fresh output directory.

## Verified investigation, failures and limits

Release MGV_v1.0_2021_07_08. Prepared 2026-11-06: 11837198 proteins and 189680 viral records; mgv_contigs.fna 8809657814 B, SHA256 1243a0359e9a2ab92c2960b49e0b2fbd0f23cab21fe83c0602b1328edcd149ef. The original hard-linked FASTA and index were replaced by independently stored, byte-verified files. New adoptions use independent copies and do not create cache links.

Metadata sizes: contig22236480 B, sample23664005 B, host17288606 B, PC281336520 B. `catalogue.sqlite` contains exact protein membership and metadata, `cache.sqlite` records source objects, `objects/<sha256>` retains content, and `ready.json` pins the release and indexes. The first PC parse hit Python's default CSV field-size limit; comma-separated gene lists require `csv.field_size_limit(2**30)`, now implemented. Temporary DB publication validates final protein/record counts.

MGV's README says prophage host flanks were removed. Full catalogue viral records are valid outputs but cannot be presented as the full original host scaffold. The strict option reports original_host_scaffold_not_in_catalogue instead. Outputs preserve BLAST columns in protein_to_contig.tsv and report requested/found counts in summary.json and on screen. Original example retrieval: 2356 proteins, 1620 catalogue records; these are example-run counts, not all-release counts.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://portal.nersc.gov/MGV/MGV_v1.0_2021_07_08/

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


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.

## Nucleotide cache storage

Cache the nucleotide catalogue in BGZF with its record index. After eviction, run prepare with the same provider cache to reacquire sequence data before cache-only extraction. Protein metadata survives eviction.
