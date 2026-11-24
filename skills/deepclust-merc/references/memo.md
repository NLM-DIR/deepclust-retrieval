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

## Local implementation and cache

Cache: `Per-search state and assets: ${SEARCH_OUTPUT}/nucleotide_by_db/merc/`.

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
Canonical workflow: [installation and retrieval](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/workflow.md).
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
MERC protein still needs a verified mapping method. The current user instruction
authorizes only this presence check; do not silently begin sequence searches,
assembly downloads, or claim the MERC protein suffix is a LOGAN contig ID.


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
--inventory,--release,--token-file; LOGAN presence needs --catalogue; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


## Authorized one-protein TBLASTN mapping: 2026-11-06

The user explicitly authorized one MERC protein -> same-SRA LOGAN contig TBLASTN
trial, overriding the earlier presence-only restriction for this specific test.
They then required DB-only cache retention and explicit parameters. This does not
change the identifier-only policy for other sources or authorize searching all
MERC/SRC proteins automatically.

One driver script:
`scripts/deepclust/providers/logan/merc_logan_tblastn.py`.
Required arguments: --proteins-tsv,--protein-id,--cache,--output. Runtime controls
--threads,--evalue,--seg,--max-target-seqs are CLI parameters with externally stored
generic defaults. The script never silently chooses the historical example protein.
Use --existing-contigs to ingest an already available same-run compressed file;
external user-supplied files are not deleted. A valid shared BLAST DB is reused
before any HEAD/GET call, even when no source FASTA/zstd remains.

Shared BLAST cache used for the trial:
`${LOGAN_CACHE}/blast/ERR1712091/`.
The script streamed `zstd -dc` directly into makeblastdb with -parse_seqids, validated
all DB records with blastdbcheck -full, saved source SHA256/ETag/size and DB file
checksums, then deleted its owned248742626-byte temporary download. It never wrote
a full decompressed assembly FASTA. Keep only DB/provenance; matching full contigs
are extracted with blastdbcmd into the requested output directory.

Observed trial: MERC_ERR1712091_495698,108aa, one source run ERR1712091.
The DB contains6025907 contigs. TBLASTN found2 significant candidate contigs.
Best: ERR1712091_314941,985nt;97.170% identity over106/108 query residues,
98% qcovhsp,E-value6.63e-69,bitscore212,reverse frame-3,subject338->21.
This is a strong same-run sequence candidate, NOT an exact full-length protein
match and NOT an inferred original MERC nucleotide-parent ID. Full-length exact
match flag is false. Preserve these distinctions in reports and downstream data.

First-run observed wall time was about187seconds:
network transfer about4seconds, makeblastdb109.479seconds, with validation/hash/
startup/search/extraction making up the remainder. Cached search function took
2.727seconds (cache check0.404,TBLASTN1.981,extraction/reporting0.309). After the
explicit-configuration refactor, a complete CLI invocation including Python startup
took4.937seconds and returned the same best candidate without downloading anything.
Use timings_seconds and whole_process_wall_seconds receipts rather than equating
function timing with process startup/total wall time.

Full contig and alignment outputs for the current explicit-parameter test:
`${CANDIDATE_SEARCH_OUTPUT}/`.
Files: query.faa,hits.tsv,tblastn.raw.tsv,best_contig.fna,
matching_full_contigs.fna,summary.json. Source version and search command are recorded.
Only one real SRA run was downloaded. Repeated benchmarks reused its DB.

A real-tool local fixture verified a full-length translated match, extraction of
the complete flanked contig (not only CDS), retention of DB/provenance only, and
repeat execution with network requests prohibited. The broader configuration
regression suite also passed (26 tests at the audit checkpoint).


## Hermetic BLAST validation fixture (2026-11-09)

GitHub's fixture failed in blastdbcheck MetaData, not in the sequence/search step.
Reproduction with the official BLAST 2.16 binary, NCBI_DONT_USE_NCBIRC=1 and an
empty BLASTDB path revealed Taxid 9606 not found; every sequence OID passed. The
NCBI CMetaDataTest unconditionally calls GetTaxInfo(9606), even without the
-must_have_taxids flag. An NCBI-configured workstation can conceal this dependency.

The test now constructs a minimal, correctly formatted taxdb.bti/taxdb.btd fixture
for Homo sapiens and supplies its directory through test-local BLASTDB/NCBI
environment settings. It downloads no taxonomy data and changes no production
cache or search settings. The full blastdbcheck -full gate remains mandatory.
Validator failures now include their log tail in the exception, so a temporary
fixture directory disappearing cannot erase the error explanation. A regression
checks that validation failure preserves supplied source data and publishes no
cache receipt or completed database.

Format/source references: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/lxr/source/src/objtools/blast/seqdb_reader/seqdbtax.cpp
and https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blastdbcheck_8cpp_source.html .


### 2026-11-09: HMP SRS-to-run trial and empty-object caveat

User-authorized HMP exploration resolved two SRS samples to eight exact
single-sample WGS runs, none present as LOGAN contig/unitig objects. Expanded
checks covered six HMP samples / 16 runs. No contig objects were available; one
unitig object (SRR8391862, 55 compressed bytes, HTTP200) decompressed to an empty
file. The other fifteen lacked unitigs. HEAD200 establishes object presence,
not a nonempty usable assembly. Inspect suspicious objects before building a DB.
No TBLASTN was run for HMP and no global HMP absence claim is justified.

merc_logan_tblastn.py now accepts explicit --sra-accession for protein IDs without
an encoded run; preserve the original protein accession and the authoritative
SRS/run mapping separately. A supplied run conflicting with an embedded MERC/SRC
run is rejected. Cached database reuse and input cleanup are unchanged. Evidence:
the configured AGNOSTOS LOGAN trial output, summarized in the single project evidence
file and PDF. The default original-parent policy for other sources is unchanged;
this similarity exploration was explicitly requested for these HMP examples.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
