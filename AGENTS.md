# Project contract

## Explicit actions; no silent changes

The user requires no symbolic links or hard links in caches. When relocating cache data,
update its consumers to use the actual location instead of creating links.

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

## Onboarding requests

When a user asks Codex to install or configure this repository, follow
[the agent setup procedure](docs/codex-onboarding.md). Perform the authorized
setup and verification; do not just return commands for the user to run.
Reuse existing installations and ask only for missing choices, access or required
approvals. Setup alone does not authorize database downloads or farm submissions.
For new users, the installed database paths are read-only inputs. Use their
own writable checkout and explicitly supplied VAST allocation for environments,
skill links, configs, outputs, logs, temporary work and writable caches. Do not
change permissions or assume a writable cache supports read-only reuse. Follow
the ownership checks in the onboarding procedure before executing setup or jobs.

## First rule: user decisions and database storage

The user explicitly requires: **Never decide anything without asking. Never guess.**
Follow choices already authorized; ask before any unspecified choice or change.
**Never create, build, stage, copy or benchmark a database in `/tmp` or another
system temporary directory.** A database is not temporary because it is being
built or tested. Use the explicitly configured VAST location. Ask before choosing
any other non-temporary location. This applies to database files and indexes of
any size. Configure database-test temporary paths explicitly on VAST as well.
Do not use a local-scratch database for a VAST performance comparison.

**First requirement: efficient batch processing for thousands of protein IDs and
scaffolds.** Use batched/grouped requests, indexed lookups, permanent shared
caches, bounded concurrency and resumable per-item outcomes. Validate realistic
batch behavior and end-to-end performance; a single-ID test is insufficient.

- Git identity email: `tolstoy@nih.gov`.
- Pass inputs, accessions/run IDs, cache/output paths, executables and credentials
  explicitly. Store configurable runtime defaults and source releases outside code.
- Default long HMM farm workers to seven days (`h_rt=168:00:00`) in external
  configuration, unless the user specifies another limit. Preserve actual limits
  in existing run provenance; changing a template does not extend running jobs.
- Retrieve full original nucleotide contigs, not only CDS regions. Preserve every
  original BLAST field, protein sequence, duplicate and one-to-many relationship.
- Do not translate nucleotide sequences or validate translations unless the user
  explicitly requests it. Do not assume a genetic code for identifier-based retrieval.
- Use official mappings. Do not silently substitute a newer assembly or infer a
  parent from a homologous sequence. SRC/MERC LOGAN trials are documented candidates.
- The requested search is TBLASTN against full nucleotide contigs. Process only
  the supplied protein IDs. Preserve downloaded project files, provider metadata,
  restoration records, full-contig exports and contig-location data.
- For LOGAN retrieval and run-level TBLASTN, read the requested release directly from the remote LOGAN source on each new request. Do not read from or populate a persistent local LOGAN cache. Retain requested full contigs, their source identifiers and the search results in the job output. For run-level TBLASTN, stream the requested S3 object through zstd decompression into TBLASTN with `-subject -`. Check the exit status of the S3 transfer, decompressor and TBLASTN before reporting results.
- Read the relevant source memo before changes; document verified findings and
  source-specific limitations. Historical notes do not override this contract.
- Keep secrets, cookies, token responses, database credentials, live caches and
  large data out of Git. Use the sample configs as templates, not job defaults.
- Run the relevant fixture tests. Do not execute a production download/search as
  a routine test. Check worker identity before signaling a live job.

## User decision rule

Ask before turning a one-time task into reusable tooling. Use a one-time procedure unless reusable code is explicitly requested; remove disposable code after the requested result is verified when instructed.

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Before starting any operation that will create thousands of files, ask for the
user's explicit permission. This includes temporary fragments, cache objects,
logs and final outputs across all workers and stages, not only files per job.
Explain the estimated file count, total size, purpose, destination and retention,
and whether a design with fewer files is available. General approval to perform
a task does not authorize an undisclosed large file count. If file creation
unexpectedly grows into thousands, stop the affected producer and ask before
continuing; do not silently allow uncontrolled proliferation.

Standing exception authorized by the user on 2026-11-12: **“for diamond always allow.”**
DIAMOND jobs have standing approval for their temporary and result-file counts;
do not ask again solely because a DIAMOND job creates thousands of files.
Keep job inputs/settings explicit and retain completion/provenance records.
This exception does not authorize unrelated indexing or cache-file proliferation.

## Full search results: no patching

User instruction on 2026-11-12: **“I don't need patched - I need full result from
scratch, if required rerun. DO NOT PATCH.”** Produce a fresh complete run with
one explicit parameter set across all database shards. Merge only validated
outputs from that run. Do not add hits or substitute selected shards from runs
with different settings into a final search result. Preserve diagnostic replays
as evidence, not as replacements for a complete production search.

## Documentation scope

Keep procedures, memos and PDFs general. Do not embed transient scheduler IDs,
PIDs, machine-specific run directories, personal collection IDs, launch clocks
or live progress as reusable instructions. Keep those values in run receipts
and the consolidated evidence file. Use explicit configurable path roles in
examples. Preserve scientific identifiers, release provenance, checksums and
completed results with their input/snapshot scope. Rebuild topic PDFs and their
master directory from the canonical source after documentation changes.

## Storage planning

Before a large download, extraction, cache/index build, sort or export, inspect
existing copies and consumers and estimate additional retained and peak temporary
space. Follow the shared storage review in
`skills/deepclust-retrieval/references/batch-protocol.md`. Prefer streaming and
compressed sources; index requested keys plus minimum source locations rather
than duplicate metadata. Benchmark bounded pilots, enforce resource/file limits
and monitor actual growth. Do not delete existing reusable data without explicit
authorization.

## Test inputs and execution

Use real project inputs and run the actual implementation being tested. For provider, cache, scheduler, and command-line workflows, verify the result with the real provider, cache, scheduler, or executable involved. Do not substitute mocked responses, fabricated outputs, or stand-in executables. If the required input or service is unavailable, report which check could not run.

## Test documentation

Whenever tests are added or materially changed, update their descriptions in
`docs/img-retrieval-validation.md`, rebuild and visually review
`reports/img-retrieval-validation.pdf`, and commit/push both with the tests.
Describe fixtures, required behavior, actual results and validation limits.
Keep numerical evidence in `data/project-evidence.json`.
