# LOGAN accession presence procedure and memo

Do not run integrity checks unless the user explicitly requests them. Downloading
or processing a LOGAN catalogue does not itself authorize an integrity check.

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

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Recorded2026-11-06. Use this for accession availability, including DeepClust SRC
runs, without downloading or searching nucleotide assemblies.

Helper: `scripts/deepclust/providers/logan/check_logan_accessions.py`.
It accepts accession/protein lists or headered/headerless BLAST TSVs and extracts
exact SRR/ERR/DRR runs. Use --protein-column member_id for expanded DeepClust hits;
for headered protein tables choose --protein-column protein_id.

```bash
python3 scripts/deepclust/providers/logan/check_logan_accessions.py --accessions runs_or_proteins.txt --verify-http --output new_presence_output
python3 scripts/deepclust/providers/logan/check_logan_accessions.py --blast hits.tsv --protein-column member_id --verify-http --workers 8 --output new_presence_output
```

Use `--verify-http` alone for live checks. Supply `--catalogue` only to compare against a specified historical listing. An unchecked listing has no presence count.
The filtered WGS/metagenome CSV is not a complete LOGAN availability catalogue and
must not be used to declare arbitrary SRA runs missing. Neither a full11GB SRA
annotation download nor assembly downloads are required for presence checks.

With --verify-http, HEAD both exact public S3 contig and unitig URLs.200 means
available,404 not found,403 forbidden (not absence), and network/5xx failures remain
unknown after bounded retries. No sequence body is downloaded. Summary distinguishes
contigs_available_runs,unitigs_available_runs,unitigs_only_runs and combined coverage.
Run presence does not identify which nucleotide record encodes an input protein.

Outputs: request.json (input SHA/options), runs.tsv, proteins_to_logan.tsv (all
input columns preserved), http_checks.json (complete HTTP evidence), summary.json.
--resume continues an identical request using saved checks; it does not refresh
old checks. For a current recheck, use a fresh output directory. Check timestamps
are recorded separately for contigs and unitigs. Summary counts protein IDs and
unique runs separately and marks assemblies_downloaded=0 and
protein_to_contig_mapping_attempted=false.

Initial production check:238 runs from1936 SRC proteins.205 contig objects and234
unitig objects were available, giving29 unitig-only runs and4 absent from both.
Available runs cover1926 proteins. Missing: SRR4028118,SRR4029077,SRR4029078,
SRR4029079. Results are dated 2026-11-06 and should be refreshed before
claiming current availability. Detailed SRC evidence/output path is in the
`deepclust-src/references/memo.md` sibling skill.

Official sources:
- https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md
- https://github.com/IndexThePlanet/Logan/blob/main/SRA_list.md
- https://s3.amazonaws.com/logan-pub/stats/logan-seqstats-contigs-v1.2.parquet
- https://s3.amazonaws.com/logan-pub/stats/logan_accessions_v1.2_SRA2025.csv.zst

Tests verify exact accession boundaries (SRR1 differs from SRR10), HTTP unknown
versus absence, no assembly download, preserved rows/AA sequences and resume
without repeating completed HEAD checks. Future findings should update both
installed and repository copies of this memo.


MERC production check at2026-11-06:14 proteins ->10 unique runs;9 have contigs and all10 have unitigs. The unitig-only run is ERR1711965. All14 proteins have an available source run. No nucleotide download/mapping was attempted. Detailed evidence is in the sibling deepclust-merc memo.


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
run is rejected. The original trial used a local database. New searches stream the remote release. Evidence:
the configured AGNOSTOS LOGAN trial output, summarized in the single project evidence
file and PDF. The default original-parent policy for other sources is unchanged;
this similarity exploration was explicitly requested for these HMP examples.
