---
name: logan-accession-presence
description: Check whether SRA runs or SRA-derived protein accessions have LOGAN contig or unitig objects, using live S3 HEAD requests without downloading assemblies.
---

# LOGAN accession presence

## Stream SRA reads during recruitment

For SRA read recruitment, pass the run accession to a streaming reader and pipe reads directly into the mapper. Disable persistent SRA caching for the job. Keep the requested recruited reads and both mates of selected pairs. Do not stage a whole run as an SRA, SRA Lite or FASTQ file, including temporary copies. Do not prefetch a run or download it to verify a checksum. Only an explicit request for a particular file or integrity check authorizes that operation.

Before launching a saved workflow, check the code path for automatic downloads and checksum gates. If direct streaming fails, report the failure and ask before switching to a disk-based approach. Check the reader and mapper exit statuses and report how many reads or pairs were processed and retained.

## Check availability

Do not run integrity checks unless the user explicitly requests them. Downloading
or processing data does not itself authorize an integrity check.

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

Before starting any operation that will create thousands of files, ask for the
user's explicit permission. This includes temporary fragments, cache objects,
logs and final outputs across all workers and stages, not only files per job.
Explain the estimated file count, total size, purpose, destination and retention,
and whether a design with fewer files is available. General approval to perform
a task does not authorize an undisclosed large file count. If file creation
unexpectedly grows into thousands, stop the affected producer and ask before
continuing; do not silently allow uncontrolled proliferation.

Read [the procedure and evidence memo](references/memo.md).
Use the live S3 object checks for current availability. Supply a local catalogue only for an explicitly requested snapshot comparison. Report contig and unitig availability separately, distinguishing HTTP 404, forbidden access and network errors.
Preserve input rows and report run and protein counts separately. Presence alone
is not a protein-to-contig mapping. Update the memo after new verified findings.

Use explicit job paths/accessions. Generic defaults and pinned source settings remain in `scripts/deepclust/runtime_defaults.json` and `scripts/deepclust/source_releases.json`; inspect --help and the memo's explicit-configuration update before reusing older commands.
