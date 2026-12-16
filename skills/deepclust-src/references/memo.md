# SRC: procedure and investigation memo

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

Identifier-only run output: `${SEARCH_OUTPUT}/nucleotide_by_db/src/`.

Scripts:
- `scripts/deepclust/providers/logan/retrieve_src_contigs.py`: identifier-only retrieval.
- `scripts/deepclust/providers/logan/merc_logan_tblastn.py`: authorized SRC/MERC same-run alignment candidates.

Legacy run source key: `src`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

Retain source SRA run provenance. Accept nucleotide retrieval only if an independent verified original protein-to-nucleotide mapping is supplied. Otherwise report protein_level_assembly_no_original_nucleotide_contig.

## Verified investigation, failures and limits

Accession family: `SRC_…`.

SRC proteins were assembled at protein level with Plass. Raw reads exist but are not a supplied assembled nucleotide contig. Reassembly/alignment would be a different workflow and is outside the current identifier-only policy. Do not backtranslate, substitute CDS, or invent nucleotide coordinates.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://github.com/soedinglab/plass

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## SRC SRA availability in LOGAN: 2026-11-06

The user explicitly requested checking only whether SRC SRA accessions exist in
LOGAN. This is now implemented in
`scripts/deepclust/providers/logan/check_logan_accessions.py`. Do not treat
SRC as having no accessible nucleotide data: its SRA source can have LOGAN contigs
or unitigs. The remaining issue is linking a particular SRC protein to a particular
LOGAN record, which this presence-only task does not attempt.

The local catalogue `${LOGAN_CATALOGUE}`
(1630143843bytes, PRE accession directories) was reused; no bulk metadata or LOGAN
assemblies were downloaded. The November check compared exact run identifiers in that snapshot with live S3 HEAD responses. For current availability, check both remote objects. A listing-only miss is not proof
that a unitig object is absent. Full source SRA annotation metadata is unnecessary
for this accession-availability question.

Dated example results for the example1936 SRC proteins /1942 hit rows:
238 unique runs;205 have contigs and unitigs,29 have unitigs only,4 have neither.
Thus234/238 runs and1926/1936 proteins have at least one available LOGAN assembly
kind. The4 missing runs (both contig/unitig HEAD404) are SRR4028118(1protein),
SRR4029077(6), SRR4029078(1), SRR4029079(2). No network-unknown results remained.
The local listing contained205 of238 runs, consistent with the contig subset;
live unitig checks establish the extra29. Do not infer that listing absence means
absence from all LOGAN data.

Run command and outputs are documented in the sibling `logan-accession-presence`
skill. Example output directory is
`${PRESENCE_OUTPUT}/`.
`runs.tsv` distinguishes contig/unitig states, sizes, URLs and check timestamps;
`proteins_to_logan.tsv` retains all original hit columns and supplied AA sequences.
`http_checks.json` preserves HTTP status/ETag/check time; summary.json records
assemblies_downloaded=0 and protein_to_contig_mapping_attempted=false.
A fixture covers exact ID boundaries, present/not-found/network-unknown states,
weighted protein coverage, preserved columns and request-checkpoint reuse.

Public object paths:
https://s3.amazonaws.com/logan-pub/c/RUN/RUN.contigs.fa.zst
https://s3.amazonaws.com/logan-pub/u/RUN/RUN.unitigs.fa.zst
Official metadata references:
https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md
https://github.com/IndexThePlanet/Logan/blob/main/SRA_list.md
The11GB all-LOGAN SRA metadata CSV and full stats Parquet are available if later
work needs annotations; this check used the already-local catalogue plus HEAD.


## Explicit parameters and external settings

Use the checkout’s shared [CLI configuration guide](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/scripts/deepclust/README.md#job-inputs-and-source-releases) for input paths, executable paths and release overrides.


## Authorized LOGAN candidate retrieval

For LOGAN retrieval and run-level TBLASTN, read the requested release directly from the remote LOGAN source on each new request. Do not read from or populate a persistent local LOGAN cache. Retain requested full contigs, their source identifiers and the search results in the job output. For run-level TBLASTN, stream the requested S3 object through zstd decompression into TBLASTN with `-subject -`. Check the exit status of the S3 transfer, decompressor and TBLASTN before reporting results. Use the source run parsed from an SRC or MERC accession and record the actual matched contig ID.

On November 12 the user explicitly requested another SRC example. The existing
script reused SRR5574344 for SRC_SRR5574344_352795, searched with the previous
E-value/SEG/thread settings, and extracted matching full records from the BLAST
database. No assembly was downloaded or decompressed. Results, timing and file
fingerprints are in SRC_LOGAN_cached_trial_20261112 in project-evidence.json.
The best result is a partial similarity candidate, not an exact full-length
protein match or an authoritative original SRC nucleotide parent. Preserve this
status when combining with identifier-based retrieval. The ID-only main driver
does not automatically invoke this AA-dependent candidate-search procedure.

## Batch searches of source runs

For a batch, group the selected proteins by SRA run. The driver streams each run’s contigs from the requested LOGAN release and records candidate alignments in the job’s `results.sqlite`. Use the same output directory only to resume an identical request. The November SRC experiment selected measured member hits with E < 0.01 in either of its two DIAMOND searches. Its cutoff applies to that experiment. The current configuration and export names are in the [batch workflow](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md#authorized-srcmerc-searches-against-logan).

## Protein-guided assembly from raw reads (2026-11-12)

The user requested an additional protein-FASTA/SRA assembly script and installation
of NCBI SAUTE first. Official release `skesa.2.4.0_saute.1.3.0_2` binaries
`saute` and `saute_prot` were installed under
`${SAUTE_ROOT}/`; installation.json records
URLs and checksums. `saute_prot` is the protein-target executable and has native
SRA support. Both version checks passed. No compilation or large test archive
was needed. The wrapper is `scripts/deepclust/search/assemble_sra_protein.py`; settings are in
`config/saute-protein.example.json`, and the full procedure is in
`docs/workflow.md#protein-guided-assembly-from-raw-sra-reads`.

Require explicit FASTA, run, genetic code, configuration and new output directory.
Do not infer the genetic code from an SRC prefix. It is intrinsic to this
protein-guided assembly, not an optional translation-validation add-on. Native
SRA access reads via the bundled NGS interface; remote read bytes are not
independently hashed. Explicit supplied reads are also supported and fingerprinted.
Live SRA access was later tested as documented below. A real-binary synthetic assembly
test recovered the target sequence plus flanks; mocked tests cover failures,
provenance and output overwrite protection. All results are assembly candidates,
not original SRC mappings. Preserve complete FASTA/GFA outputs, with the configured
variant cap and extension limitations. Keep raw-read assembly outputs in their own job directory.
Numerical validation/provenance is in the canonical project-evidence.json record
`SAUTE_installation_20261112`.

## Completed SAUTE trial and log interpretation (2026-11-13)

The user selected genetic code 11, then requested a restart with 16 threads and
a large initial Bloom filter. The original four-thread job was stopped and its
logs/settings retained. The replacement config uses estimated_kmers=8000, in
millions, based on the original run's observed distinct-k-mer estimate. This is
an explicit experiment setting, not a new universal default. The evidence record identifies the result directory.
The completed run validated direct SRA reading but produced no assembly. All
counts, timings, input/output/source fingerprints and diagnosis are recorded in
`SAUTE_SRC_ERR1700690_515029_completed_20261113` in project-evidence.json.

For this release, the protein-assembler log's Periodic points fields mean
periodic-position count, seed-position count, target length / X-masked residues.
Seed kmers counts local graph candidates, not recovered contigs. In
`guidedassembler.hpp`, total_length increases immediately after StartNewAssembly
and never decreases. Length 0/0 thus establishes that no seed started assembly.
The two preceding rejection branches are CheckSeed (primary graph connectivity)
and the seed's poorly aligned terminal-span check. Existing stdout/stderr cannot
count how many were rejected at each branch. The secondary graph is not used by
CheckSeed, and downstream target-coverage/variant filters cannot cause this
pre-start zero-length outcome. Do not label seeds exact protein matches or claim
all failures are due to insufficient coverage. Per-seed diagnostic counters would
be needed for a branch-specific explanation. No such modified rerun is authorized
by a request simply to analyze stdout.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.

## Full SRC–MGnify SRA-run comparison

For a full database comparison, use all SRC accession rows from the completed
DeepClust accession/cluster index and the release-restricted MGnify ERZ-to-SRA
mapping. Do not use a search-hit subset or infer runs for unresolved assemblies.
The one-time analysis is `scripts/deepclust/audit/compare_src_mgnify_runs.py`;
all input paths, validation totals and resources come from its external config.
Completed results, checksums and exact settings are consolidated in
`SRC_MGnify_full_SRA_run_comparison` in `data/project-evidence.json`. The separate
`reports/src-mgnify-sra-comparison.pdf` explains the comparison, and
`data/src-mgnify-sra-runs.tsv.gz` contains every run and assembly association.
“Only” refers to these pinned resolved lists, not global biological absence.
