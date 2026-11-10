# SRC: procedure and investigation memo

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

No original nucleotide contig defined by the protein-level catalogue accession alone.

## Local implementation and cache

Cache: `No dedicated global cache yet; existing run state and assets: /netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/src/`.

Scripts:
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/retrieve_src_contigs.py`

Legacy run source key: `src`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

Retain source SRA run provenance. Accept nucleotide retrieval only if an independent verified original protein-to-nucleotide mapping is supplied. Otherwise report protein_level_assembly_no_original_nucleotide_contig.

## Verified investigation, failures and limits

Accession family: `SRC_…`.

SRC proteins were assembled at protein level with Plass. Raw reads exist but are not a supplied assembled nucleotide contig. Reassembly/alignment would be a different workflow and is outside the current identifier-only policy. Do not backtranslate, substitute CDS, or invent nucleotide coordinates.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://github.com/soedinglab/plass

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## SRC SRA availability in LOGAN: 2026-11-06

The user explicitly requested checking only whether SRC SRA accessions exist in
LOGAN. This is now implemented in
`/home/tolstoy/LOGAN.dir/scripts/deepclust/check_logan_accessions.py`. Do not treat
SRC as having no accessible nucleotide data: its SRA source can have LOGAN contigs
or unitigs. The remaining issue is linking a particular SRC protein to a particular
LOGAN record, which this presence-only task does not attempt.

The local catalogue `/home/tolstoy/LOGAN.dir/data/catalogs/LOGAN.dir.list.txt`
(1630143843bytes, PRE accession directories) was reused; no bulk metadata or LOGAN
assemblies were downloaded. Search it once with rg for exact run boundaries, then
optionally verify both public S3 objects by HEAD. A listing-only miss is not proof
that a unitig object is absent. Full source SRA annotation metadata is unnecessary
for this accession-availability question.

Live results at14:07 EST for the example1936 SRC proteins /1942 hit rows:
238 unique runs;205 have contigs and unitigs,29 have unitigs only,4 have neither.
Thus234/238 runs and1926/1936 proteins have at least one available LOGAN assembly
kind. The4 missing runs (both contig/unitig HEAD404) are SRR4028118(1protein),
SRR4029077(6), SRR4029078(1), SRR4029079(2). No network-unknown results remained.
The local listing contained205 of238 runs, consistent with the contig subset;
live unitig checks establish the extra29. Do not infer that listing absence means
absence from all LOGAN data.

Run command and outputs are documented in the sibling `logan-accession-presence`
skill. Example output directory is
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/src/logan_presence_20261106/`.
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
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`/home/tolstoy/LOGAN.dir/scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; LOGAN presence needs --catalogue; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.
