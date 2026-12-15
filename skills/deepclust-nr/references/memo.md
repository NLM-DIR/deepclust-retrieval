# NCBI NR: procedure and investigation memo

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

coded_by, single-accession IPG group and direct ELink retrieval implemented; a complete audit separates suppressed proteins from missing pipeline mappings.

## Local implementation and cache

Cache: `Per-search state and assets: ${SEARCH_OUTPUT}/nucleotide_by_db/nr/`.

Scripts:
- `scripts/deepclust/providers/ncbi/retrieve_nr_contigs.py`

Legacy run source key: `nr`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Current reusable procedure

IQ is retired and must not be used. The required order is **public IPG first,
then ID → GLink → ID**, including when IPG succeeds. `nr_internal_id.py` retains
the union by exact nucleotide accession/version and all mapping observations.
It resolves exact protein versions to GIs in ID, requests `protein_nuccore`
links from GLink, and resolves nucleotide GIs to primary accession versions in ID.
GLink positions are kept as returned; their coordinate convention has not been
established here. Service errors remain distinct from successful responses with
no link. A live service test succeeded, but the complete ID route has not yet
been validated end to end.

Public mapping also keeps coded_by links and consults IPG even when coded_by
exists. ELink is used when those public sources provide no nucleotide accessions.
Public and internal mapping errors remain visible; a recovered record does not
make a failed occurrence census complete. The supplied AA, when present, is checked
against the exact public protein record. No nucleotide translation is performed.

Sequence acquisition uses a direct internal ID2/idfetch request, then public
nuccore EFetch for the same exact accession/version if needed. Do not reuse or
create a persistent NCBI nucleotide sequence cache. Preserve full records in the requested output and
source evidence. Never replace a complete contig with CDS coordinates.

The `scripts/deepclust/retrieval/retrieve_nucleotides.py` accepts NR `mapping_mode: public_then_internal`
and an explicit `internal_config` pointing to the NR route configuration. It
prepares its own requested-ID list and output directory, preserving configured
cache, credential and executable paths. `mapping_mode: public_only` is an explicit
alternative for environments without internal access. Missing internal configuration
is reported; it does not silently reduce a requested combined lookup to public-only.
Older cache records without a completed union-policy marker are remapped. New markers do not retroactively validate
old production counts.

## Verified investigation, failures and limits

Accession family: `NR_<protein accession>`.

Example run: 1103 proteins retrieved, 514 no_coded_by_mapping. Lack of coded_by does not establish impossibility: NCBI IPG can map nonredundant proteins, including many WP accessions, to nucleotide occurrences. That initial gap was addressed by the completed audit documented below. Do not silently choose a single genome for a protein with several official occurrences. Shared Client HTTP cache is currently in the source run.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://www.ncbi.nlm.nih.gov/ipg/docs/about/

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


## Completed NR accession audit: 2026-11-06

All 514 previously unresolved proteins were WP RefSeq accessions. The original
worker stopped after coded_by and therefore missed the official IPG route.
The new nr_mapping_audit.py validates each exact protein accession/version and
supplied AA against the cached NCBI protein record, queries IPG in batches, and
uses individual-accession IPG requests when the requested WP row is absent.
An individual IPG query can return only INSDC protein annotation rows from the
same identical-protein group. Accept those official group links only for the
validated single query; do not assign unrelated rows from a multi-query batch.
Reject multiple-group single-query replies. N/A is not a nucleotide accession.

For proteins with no IPG nucleotide location, query ELink dbfrom=protein,
db=nuccore. Accept direct protein_nuccore/protein_nuccore_wp/mRNA relationships,
not similarity links. Verify exact-version nucleotide metadata with ESummary;
some WGS contigs are unindexed there but retrievable as full FASTA by EFetch.
Network/schema errors remain incomplete checks, never absence.

Result: 1617 input proteins; 1103 previously retrieved. Of 514 investigated,
484 now have official links to 1324 unique nucleotide accessions; all 1324 were
verified (1250 through metadata and 74 by complete-FASTA fallback). 30 have no
IPG or direct ELink nucleotide location, and all 30 protein ESummary records
are suppressed with the reason: no longer annotated on any genome. This does
not prove that the historical underlying DNA never existed. There were zero
incomplete checks. Most newly linked complete FASTAs have not been downloaded;
the audit leaves source task state unchanged. Do not report 1587 as already
retrieved FASTAs; it is 1103 retrieved plus 484 newly mapped proteins.

Audit exports:
${NR_AUDIT_OUTPUT}/
- all_protein_accessions.tsv: every input protein and audit outcome.
- no_nucleotide_found.tsv and no_nucleotide_found.accessions.txt: all 30 failures.
- official_nucleotide_links.tsv: all retained official mapping rows.
- protein_record_status.json: NCBI suppression/status evidence.
- nucleotide_records.json: verified nucleotide metadata and errors.
- hits_with_audit.tsv: all original hit columns and AA preserved.
- summary.json, status.json, launch.json and worker.log: receipts/progress.

The audit CLI requires --root (prepared nucleotide_by_db), --cache (request-cache
parent), and --output. --batch-size and --summary-batch-size use external runtime
configuration; provider URLs are external source settings. Existing run-root
cache/ requests are reused when --cache points to the prepared root.
Long audits run under nohup; a per-output audit.lock prevents concurrent exports.

The reusable resolve_nr worker now follows coded_by -> single-accession IPG ->
direct ELink, with exact version/AA validation, complete nucleotide retrieval,
and official evidence retained. Shared strict parsers live in ncbi_protein_links.py.
Six NR-specific tests and six existing Metaclust regression tests passed.
These cover alternate INSDC rows, N/A rejection, multiple-group/error handling,
exact versions, sequence mismatches, full-contig retrieval and ELink rescue.

Failure-reason reporting update (2026-11-06): resolve_nr now queries the official protein status when all nucleotide-link routes are empty and emits suppressed_protein_no_nucleotide_mapping with the NCBI explanation. Other missing mappings, protein-version/AA mismatches and request errors retain separate detailed reasons in unresolved.tsv. The existing audit exports already contain provider reasons; failure_reasons.tsv is a concise accession/status/reason export for the 30 suppressed proteins. Six NR tests pass, including suppression-reason propagation and transient status errors.


## Internal ID recovery supersedes public-only failures: 2026-11-06

Historical result: the retired internal link-table route described below was used
in 2026-11. Do not use it for new queries. Preserve the
public coded_by/IPG/ELink procedure as a fallback for other environments. Do not
remove earlier public-interface evidence or describe suppression as proof of
unrecoverable historical DNA.

The working legacy interface directory is
${NCBI_INTERFACE_ROOT} (the old ${LEGACY_INTERFACE_ROOT}
symlink points to an absent /panfs target). FindWP.sh demonstrates the exact
internal relation: {{site.ncbi.id_database}}..SeqId -> protein GI -> {{site.ncbi.links_database}}..NucWPLinks ->
nucleotide GI -> primary nucleotide SeqId and {{site.ncbi.id_database}}..GI.sequence_version.
Connect read-only using sqsh to {{site.hosts.id_server}}/{{site.ncbi.id_database}}. The existing connection
script supplies the guest credential; never copy its value into documentation,
SQL, receipts or logs. Do not execute FindWP.sh as-is: it writes fixed temp files
and launches other tools. The new CLI parses only its existing -P credential.

Pin protein version with the protein GI sequence_version. Retain all returned
NucWPLinks rows, including states 0 and 2; filtering to current annotation links
loses the suppressed cases. Preserve raw state and update date without assuming
state semantics. Returned nucleotide GI plus exact accession/version and length
provide the retrieval identity. The tested 30 suppressed proteins had 33 retained
relationships leading to 32 distinct nucleotide records; all 30 were recovered.
States were 0 for 18 rows and 2 for 15 rows. The public IPG/ELink failure report
remains valid as a public-interface-only observation, but is superseded for actual
recoverability by this successful internal follow-up.

Internal full-sequence retrieval works with /netopt/ncbi_tools64/bin/idfetch
(seqfetch), explicit -id ACCESSION.VERSION -t 5 -c 1 -display-gi false, and an
explicit config containing [genbank] loader_method=id2 and [ID2]
CONN_SERVICE_NAME=ID2_INTERNAL. The older IdScan.ini pubseqos configuration failed
to connect to its PUBSEQ_OS server as the configured personal user and was stopped
after a bounded 45-second probe. No automatic public fallback was used for the
successful 30-protein retrieval. Do not reuse the old retry=100 config blindly.

Current script: scripts/deepclust/providers/ncbi/nr_internal_id.py.
Its ID → GLink → ID route accepts versioned protein accessions and needs explicit
inputs, output and cache paths, connection-script, SQL client, sequence fetcher,
configuration, and a GLink URL via `--glink-url` or site configuration.
The old connection script supplies a credential but is not executed. ID queries
are SELECT-only. No complete end-to-end validation has yet been performed.

Persistent cache: ${NCBI_ID_CACHE}/nucleotides/ contains
ACCESSION.VERSION.fna, .json receipts with file SHA256/GI/length/fetch date, per-record
locks and fetch logs. Validate exact FASTA ID, complete length against ID metadata,
nucleotide alphabet and cached checksum. Reuse cached records on later searches.

Results: the configured NR mapping output directory contains internal_nucleotide_links.tsv,
retrieval_report.tsv, recovered_full_contigs.fna (32 records), query SQL/raw receipts,
summary.json, launch.json, internal_id2.ini and worker.log. All 30 downloaded and
published into NR state. NR total is now 1133 retrieved proteins; the other 484
have verified public mappings but their complete FASTAs are still pending. The
older no_coded_by_mapping state on those 484 is historical, not evidence of no DNA.
The NR hits_with_nucleotides.tsv preserves every original hit field and AA sequence.
Three internal-interface tests passed (version-pinned/read-only query, historical
states, complete-record ID/length validation, cache reuse and checksum rejection).


## Mapping and sequence-retrieval evidence

The current procedure above replaces the earlier fallback-only mapping order.
`public_mapping.json` records the completed public phase; `internal_nucleotide_links.tsv`
retains raw internal links. Per-protein reports preserve mapping attempts, completeness,
all source observations and sequence retrieval attempts. A shared accession is fetched
once, without losing either mapping source. An internal-only accession is retained
even when public IPG has live links for other occurrences.

The public-only wrapper remains available for explicitly selected portable use.
`nr_mapping_audit.py` remains a read-only audit; its historical counts do not imply
that an internal/public union census was performed.

Shared nucleotide cache entries record the actual sequence retrieval method,
all failed/successful retrieval attempts, checksum and provenance. Verified full
records already in the supplied NR run can be adopted without another transfer.
Corrupt cache data are reported instead of silently accepted. Receipt publication
precedes the atomic FASTA rename. SQL timeout/error descriptions never serialize
credential-bearing argv. Do not copy credentials into receipts or documentation.

A protein with only some linked records recovered is partially_downloaded: its
successful records remain in FASTA, protein_to_contig.tsv and the full-row hit
export, while unresolved.tsv retains the failed-link reasons. Output columns
nr_mapping_method and nr_retrieval_method distinguish the two stages. Summary
separates fully retrieved proteins from proteins with any nucleotide record.

Focused validation: 9 internal/fallback tests, 7 public NR mapping tests, 6 existing
Metaclust tests and 4 external-configuration tests passed. Cases cover both mapping
and retrieval fallbacks in order, cache reuse, exact accession/version and full
length, incorrect-version rejection, partial-link preservation, public mapping
without DNA download, and sanitization of credential-bearing timeout errors.

Applied under nohup to the remaining 484 NR proteins:
the configured NR fallback output directory
Input is remaining_accessions.txt; state.before.sqlite preserves the initial task
state. launch.json records all explicit arguments. Internal mapping found all 484
proteins, 1785 relationships and 1612 distinct nucleotide records with no internal
query errors. Consult live status.json/summary.json for completion and retrieval
fallback counts. Do not describe this plan as completed retrieval until verified.


Final completion verified2026-11-06: NR status.json is complete, all1,617requested
proteins have full nucleotide records, totaling2,556unique records. All30suppressed
public-only failures and484previously pending mapped proteins were recovered.
Revision5 of the project PDF compares this internal/public fallback procedure with
IMG GFF/assembly indexing and MGnify release/analysis-version resolution.


## Protein hash classification audit (2026-11-08)

This is separate from protein-to-nucleotide retrieval. The explicit input is the
completed IPG20-minus-DeepClust A20 hash export; the comparison target is a pinned
NR BLAST snapshot. The requested classes are Animals, Plants, Fungi, Protists,
Bacteria, Archaea and Viruses, with unresolved taxonomy audited separately.
Plants includes all Archaeplastida represented by Viridiplantae, Rhodophyta and
Glaucocystophyceae. Protists is the operational remainder of classified Eukaryota;
broad ambiguous ancestors and generic unresolved eukaryotes are not forced there.

Entry point: scripts/deepclust/hashing/nr_category_compare.py --config FILE. All database,
input, cache, output, executable, taxonomy-anchor and resource settings are explicit
in the configuration; use config/nr-category-scan.example.json as a template.
The input index is prepared/validated by nr_category_inputs.py, which caches the
official taxonomy dump with published MD5 and handles merged taxids.

Stream each NR volume as OID/sequence separately from all OID/accession/taxid/
leaf-taxid deflines. BLAST prints several deflines for one OID; hashing a combined
sequence/defline dump would repeat sequence work. Hash once per OID with the same
uppercase/remove-one-terminal-stop normalization. Prefer leaf taxids when present.
A shared atomic mask records every class for a matching input hash; persist masks
before committing volume receipts. Failed or incomplete volumes cannot establish
final absence counts. Source fingerprints prevent silent snapshot substitution.

Matched inputs produce classification counts, not a matched-accession export.
NR hashes outside the input produce one representative per hash/class, globally
deduplicated across deflines, OIDs and volumes. Select the smallest reported
accession, with raw taxid as tie-breaker. A hash may appear in multiple classes;
class counts therefore overlap. Outside-input NR proteins may already occur in
DeepClust, because the supplied input itself excludes DeepClust hashes.

The final table is compressed TSV (sha256, category, protein_accession, taxid).
Parquet is only the temporary aggregation representation and is removed after
TSV conversion validates the row count. No full extracted NR FASTA is retained.
Runtime checkpoints and large outputs stay outside Git. All calculated repository
statistics go to the existing data/project-evidence.json; do not create per-run
report files. publish_nr_statistics.py can wait for the validated summary, merge
only that statistics section, and commit/push only the configured tracked file.
It verifies the branch and refuses publication with unrelated staged changes.
See scripts/deepclust/README.md for details; counts are intentionally not repeated
in this memo.


## Validation/provenance audit (2026-11-08)

The original IPG digest conversion manifest explicitly records upstream sequence
normalization and alphabet as unverified. IPG20 is a local label on the internal
internal Cassandra hash-only export, not proof of a dated public release or identical
normalization. Keep verified digest-set arithmetic separate from biological
protein-absence conclusions. Source query and provenance gaps are preserved in
records.validation_provenance_audit of data/project-evidence.json.

The complete mask histogram supports exact category multiplicity reconciliation.
Use audit_report_evidence.py with explicit paths; no NR rescan is necessary.
Strict pre-fix scanning inspected every sequence byte and rejected 0xFF; a
completed volume therefore cannot contain it. Completed sequence counts match
BLAST metadata. Only failed volumes required decoder replay. `%f` from the same
pinned OID validates `%s` 0xFF as `*`; preserve internal stops. Targeted aliases use
DBLIST pointing to the original volume and FIRST_OID/LAST_OID equal to OID+1
(1-based inclusive). Never substitute a newer public protein sequence.

Retrieval success means at least one full record, not a proven all-occurrence
census. Public mapping validates supplied protein sequence; internal NucWPLinks
does not independently translate each nucleotide CDS. Do not conflate source
protein equality, nucleotide byte integrity, and translation validation.


## ID-only external entry point

`scripts/deepclust/retrieval/retrieve_nucleotides.py` accepts mixed protein IDs without supplied AA sequences.
Its NR adapter uses public coded_by/IPG/ELink mapping and full-record retrieval,
so it can run outside NIH. `--accessions-only` stores expected AA as NULL;
identifier relationships are authoritative evidence, not supplied-AA validation.
Existing callers supplying AA still enforce the sequence check. No translation
was added. The NIH internal/public fallback workflow remains separate and may
recover suppressed records unavailable through public interfaces.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.
