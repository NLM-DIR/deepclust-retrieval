# Metaclust: procedure and investigation memo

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


## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

Implemented INSDC, UniParc/GenBank/IPG/PATRIC, original JGI scaffold, and OM-RGC/Tara retrieval. Some source IDs remain unresolved; inspect live state.

## Local implementation and cache

Cache: `${METACLUST_CACHE}/`; per-search state remains in that search's `nucleotide_by_db/metaclust/`.

Scripts:
- `scripts/deepclust/providers/metaclust/retrieve_metaclust_contigs.py`

Legacy run source key: `metaclust`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

Use source-verified embedded INSDC nucleotide accessions or a supplied protein-to-contig mapping and original assembly FASTA. Do not treat a sample/run ID, arbitrary numeric suffix or assembly accession as a contig accession.

## Verified investigation, failures and limits

Accession family: `Metaclust_…`.

Metaclust combines sources. A returned nucleotide record may be transcript rather than genomic DNA; preserve record kind and provenance. A single generic regex is not proof of every accession grammar. The initial adapter lacked source-specific maps; the later implementation section records the verified routes added. Remaining unmapped source IDs are still explicit.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://eutils.ncbi.nlm.nih.gov/entrez/eutils/

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## Bulk resolver implementation and live acquisition: 2026-11-06

Permanent Metaclust cache is now `${METACLUST_CACHE}/`.
Do not use the earlier "no dedicated cache" description as current state.

Input audit of the example 2318 proteins: 1067 embedded INSDC accessions were
already downloaded, 588 were legacy JGI scaffold IDs, 530 OM-RGC IDs, 112 UniParc
IDs, and 21 other source IDs. A generic accession regex had wrongly sent 13 UPI
IDs and one JGI project-like numeric ID to nuccore; `direct_accessions` now accepts
only explicit `gb|`, `emb|`, `dbj|`, `tpg|`, `tpe|`, `tpd|` nucleotide fields for
Metaclust. Do not classify UPI IDs as nucleotide accessions.

### GenBank protein interface and UniParc

`metaclust_genbank.py --root /path/to/run/nucleotide_by_db` validates each UPI
accession sequence against the supplied AA, retrieves the full official UniParc
cross-reference stream, collects versioned RefSeq/EMBL protein accessions, and
queries NCBI protein EFetch in batches of 20. It follows `coded_by`; records without
that relation use batch IPG. Only exact versioned protein rows from IPG are
accepted. Retrieve full nuccore records and preserve all supported links; never
slice CDS. RNA/genomic record kind must not be assumed from a protein ID alone.
The first pass resolved 70 of 112 UPI proteins through this route, with no UniParc
mapping errors or GenBank batch errors. Some archived protein accessions have no
current IPG record; retain that limitation instead of substituting a newer ID.

UniParc PATRIC/SEED `fig|...peg...` cross-references can be queried by exact
`patric_id` through `https://www.bv-brc.org/api/genome_feature/`. Join the official
parent genome/accession to `genome_sequence/`; its JSON contains the complete
original scaffold DNA and length. Verify the feature's AA MD5, parent length,
strand-aware CDS coordinates and published CDS nucleotide MD5 before accepting
the full scaffold. BV-BRC stores the DNA checksum in lowercase; accept the hash
of either case normalization of the same DNA. This is locus validation, not a
sequence search. The `--patric-only` mode added 25 more UPI proteins, leaving 17
unresolved UPI IDs after both routes. Example UPI0004B16A9E ->
fig|1384063.4.peg.3649 -> genome1384063.4/JAGQ01000004, full 2261011 bp scaffold.

API RQL delimiters must remain literal: use
`?eq(patric_id,fig%7C1384063.4.peg.3649)&limit(2)&http_accept=application/json`.
URL-encoding the entire RQL key made Solr treat the comma as part of a field name
and return HTTP400. Keep evidence in `uniparc_genbank_mapping.json`, URL cache
receipts, and per-contig task metadata. Worker launch/log files are under the
permanent cache (`genbank_worker.*`, `patric_worker.*`).

### Original JGI assemblies and tape requests

`metaclust_jgi.py --root /path/to/run/nucleotide_by_db` parses
`<portal>_<assembly_number>.scaffolds.fasta_<contig>_<gene>` while retaining embedded
underscores in the portal label. Resolve the legacy JGI portal redirect and use
its exact `JGI_ID` advanced query. Select only the original assembly-number FASTA,
not a newer reassembly or annotation bundle with different contig IDs. If the
legacy portal points to the wrong project, search the full original filename
and require an exact match. Duplicate copies with identical size/MD5 can be
reused; different-content files with the same name remain ambiguous.

The 178-project audit found 175 unambiguous files, total121052187001 bytes
(121.05GB decimal); 30969006531 bytes were already RESTORED in the initial audit.
`LakMenE01Jun11ns` redirected to project1017340, but hits require1017448: exact
filename search found the correct17951314-byte file in IMG_SP-1017448 for198 proteins.
WetSurMetagenome_2 has two different-content original-name FASTAs; do not pick
one arbitrarily. The remaining original source ambiguities are preserved in
`jgi_audit.complete.json`. The audit may be repeated using cached inventories.

`jgi_queue/download_plan.json` and `restoration_queue.sqlite` keep the durable
selection, source grouping, request payloads, statuses and errors. The initial
135 on-tape files were registered as702993–702999; the extra exact-filename file
was added in a separate request after reloading the plan. Check live request
rows for the final ID. Preserve existing request IDs; do not duplicate POSTs.

The downloader reuses `${IMG_CACHE}/` immutable objects,
project aliases `Metaclust_JGI_<portal>`, source checksums and FASTA byte indexes.
For encoded original scaffold IDs, a GFF is unnecessary. Match the entire exact
FASTA ID and export complete scaffolds with project-qualified record IDs. Token
reload/network waits are supported. These FASTAs without GFF are not automatically
IMG gene-index projects. Do not count cache files as extracted proteins.

### OM-RGC v1 crosswalk and Tara full scaffolds

`metaclust_omrgc_metadata.py` downloads the original
`https://ocean-microbiome.embl.de/data/OM-RGC_seq.release.tsv.gz`,8346093229bytes,
MD5 `74cb7a263ba785df918210b2ec4560fe`. Its full SQLite index (`omrgc_v1.sqlite`)
contains40154822 exact `OM-RGC_ID -> GeneID` links and a source receipt. It does
not use the final TSV gene-nucleotide column as full-contig output. Download
completed and indexing finished during this retrieval; inspect omrgc_status.json.

`metaclust_omrgc_contigs.py` waits for the verified index, exports
`omrgc_source_mapping.tsv`, groups original Tara GeneIDs by sample, removes only
the documented terminal `_gene<number>`, and matches the resulting full contig
ID against the original sample's `.assembly.tsv.gz`. The published MD5 list hashes
the uncompressed assembly table: consume the entire table and verify its hash
before publishing any extracted record. Never return the shorter gene sequence.
For example OM-RGC.v1.000586443 ->
TARA_037_MES_0.1-0.22_scaffold11745_1_gene12232 -> original scaffold
TARA_037_MES_0.1-0.22_scaffold11745_1. The source table exposes this exact header.

Reuse already downloaded Tara assets in `${AGNOSTOS_CACHE}/assets/`
when present; otherwise fetch once into Metaclust_cache/assets. Source URL hashes,
locks and receipts prevent duplicate transfer. Source state/plan are
omrgc_contigs_status.json and omrgc_source_download_plan.json. The first source
groups retrieved successfully, bringing total Metaclust retrieval to1308 proteins
in the dated audit; this is a dated observation, not a final/current total.

An exploratory ENA project manifest is saved as ena_tara.tsv/ena_tara_assemblies.tsv.
A direct nuccore text search for an original Tara scaffold found no record; the
NCBI assembly report for GCA_001048895.1 had `na` sequence names and could not
restore original scaffold aliases. Do not infer mapping by row order. The original
Tara assembly TSV provides the exact identifiers and is the working route.

### Jobs, outputs and validation

Launch long helpers with nohup and log to the permanent cache. JGI, GenBank and
OM-RGC workers coordinate `metaclust/worker.lock` while publishing task updates.
They preserve existing downloaded tasks in state.sqlite. `hits_with_nucleotides.tsv`
retains all original hit columns and protein AA sequences and expands one-to-many
nucleotide links. Other outputs are full_contigs.fna, protein_to_contig.tsv,
unresolved.tsv, per-record FASTAs and status.json. A finished source pass is not
complete retrieval if other sources remain unresolved.

Six local tests passed: strict accession classification, all GenBank coded_by/IPG
links, legacy portal/contig parsing, complete scaffold extraction with all BLAST
columns, both-strand BV-BRC checksum validation, and Tara uncompressed MD5 rejection
before publication. CLI syntax checks passed. See tests/test_metaclust_retrieval.py.


2026-11-06 network-recovery update: restoration pollers exited after repeated JGI read timeouts/HTTP522. Watch mode now keeps retrying transient connection/timeouts and HTTP408/429/5xx every poll interval until the configured maximum wait, preserving registered request IDs. Nontransient HTTP4xx and explicit failed request states still stop. A fixture verified three failed polls followed by READY without resubmission. Both pollers were restarted under nohup.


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


## Current IMG acquisition policy (2026-11-09)

The temporary scaffold-only policy is superseded. The user authorized selected
whole-project downloads and persistent indexes for reuse. Pass the driver’s
explicit whole_project scope and all job/cache paths. Preserve existing cache.
The optional targeted-export route remains documented in docs/img-scaffold-retrieval.md.


## ID-only external entry point

The root `retrieve_nucleotides.py` runs direct official INSDC mappings and the
optional UniParc/GenBank/IPG bridge. For an ID-only UniParc task, the exact UPI
record supplies the source AA for existing cross-reference checks; the code
checks the returned UniParc ID. No nucleotide translation is introduced.
OM-RGC and JGI-specific acquisition remain separate procedures unless verified
mapping/full-contig assets are supplied to the generic adapter. Do not describe
all historical Metaclust source routes as automatically acquired by this driver.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
