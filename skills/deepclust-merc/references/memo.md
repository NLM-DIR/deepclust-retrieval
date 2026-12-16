# MERC: procedure and investigation memo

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

No original nucleotide contig defined by the protein-level catalogue accession alone.

## Identifier-only retrieval

Job output: `${SEARCH_OUTPUT}/nucleotide_by_db/merc/`.

Scripts:
- `scripts/deepclust/providers/logan/retrieve_merc_contigs.py`

Legacy run source key: `merc`.

## Reusable procedure

Retain source SRA provenance and report protein_level_assembly_no_original_nucleotide_contig unless a verified independent nucleotide mapping is available.

## Verified investigation, failures and limits

Accession family: `MERC_…`.

MERC is a protein-level assembly catalogue. A source run accession does not identify an assembled nucleotide contig. Identifier-only retrieval cannot create a nonexistent parent contig. Keep this structural limitation distinct from temporarily inaccessible source files.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://github.com/soedinglab/plass

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## MERC SRA -> LOGAN availability: 2026-11-06

The user requested SRA run presence only. All14 MERC protein accessions encode an
unambiguous ERR run; there are10 unique runs. The reusable
`scripts/deepclust/providers/logan/check_logan_accessions.py` checked the
existing local1.6GB catalogue and live S3 HEAD for both contig/unitig objects.
All10 runs are present:9 have contigs and unitigs;1 has unitigs only. Available
runs cover all14 input proteins. No HTTP unknown states or missing runs remained.
Unitig-only run: ERR1711965.

Example invocation:

```bash
python3 scripts/deepclust/providers/logan/check_logan_accessions.py --blast /path/to/nucleotide_by_db/merc/hits.tsv --protein-column member_id --verify-http --output fresh_presence_output
```

Example result directory:
`${PRESENCE_OUTPUT}/`.
Read runs.tsv for exact URLs/check times and proteins_to_logan.tsv for all original
hit columns and protein AA sequences. summary.json and http_checks.json retain
counts and HTTP evidence. The local listing matched9 runs; it does not establish
absence of unitigs for the tenth. No assemblies were downloaded, and no
protein-to-specific-LOGAN-contig mapping was attempted.

MERC Plass protein IDs identify their source SRA run, not a nucleotide contig.
LOGAN offers nucleotide assemblies of those same runs, so nucleotide availability
is established. Selecting the full LOGAN nucleotide record encoding an individual
MERC protein still needs a verified mapping method. The November presence survey stopped at the run level. A separate same-run search requires the amino-acid sequence.

## Explicit parameters and external settings

Use the checkout’s shared [CLI configuration guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/scripts/deepclust/README.md#job-inputs-and-source-releases) for input paths, executable paths and release overrides.


## Same-run TBLASTN

Supply the protein sequence, run accession, LOGAN release and search settings to the [single-protein driver](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/scripts/deepclust/README.md#job-inputs-and-source-releases). It searches the remote contigs and retrieves the full matching records. An independently supplied SRA accession must agree with any run encoded in the protein ID.

In the November 2026 trial, `MERC_ERR1712091_495698` (108 aa) matched two contigs in ERR1712091. The best match, `ERR1712091_314941` (985 nt), covered 106 residues at 97.17% identity in frame −3, positions 338–21 (212 bits, E = 6.63 × 10⁻⁶⁹). This identifies a candidate in the source run. The original MERC nucleotide parent remains unresolved.

A separate HMP survey found no contig objects for 16 runs. The only available unitig object, for SRR8391862, decompressed to zero sequence records. HTTP 200 alone establishes that the object exists. The [presence memo](../../logan-accession-presence/references/memo.md) records the survey scope and checks.

## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
