# Metaclust: procedure and investigation memo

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

Implemented INSDC, UniParc/GenBank/IPG/PATRIC, original JGI scaffold, and OM-RGC/Tara retrieval. Some source IDs remain unresolved; inspect live state.

## Local implementation and cache

Cache: `${METACLUST_CACHE}/`; per-search state remains in that search's `nucleotide_by_db/metaclust/`.

Scripts:
- `scripts/deepclust/providers/metaclust/retrieve_metaclust_contigs.py`

Legacy run source key: `metaclust`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

Use source-verified embedded INSDC nucleotide accessions or a supplied protein-to-contig mapping and original assembly FASTA. Do not treat a sample/run ID, arbitrary numeric suffix or assembly accession as a contig accession.

## UPI retrieval procedure

Use this procedure for a list of UniParc IDs, including `metaclust_all_UPI...`
members. Preserve the exact submitted IDs in outputs; strip the source prefix
only for the UniParc request. Do not submit a UPI to nuccore or infer nucleotide
accessions from a protein identifier.

1. Check `${COMMON_CACHE}/protein_nucleotide.sqlite` and
   `${COMMON_CACHE}/protein_metadata.sqlite`. Reuse verified records with their
   source/release evidence. A cache miss requires source lookup. Check the live
   service response and distinguish connectivity/schema errors from no match.
2. Read both `https://rest.uniprot.org/uniparc/{UPI}.json` and
   `https://rest.uniprot.org/uniparc/{UPI}/databases/stream?format=json`.
   Verify the returned UPI; preserve the complete reference inventory, versions,
   active flags and protein sequence. Do not limit references to active entries
   or RefSeq/EMBL: inactive WormBase, PRF and patent references can resolve.
3. Use the existing full retrieval entry point for automated routes. Copy the
   repository's `config/protein-id-retrieval.example.json`, set the explicit
   contact/cache/provider settings, and enable
   `providers.metaclust.genbank_bridge: true`. For prefixed Metaclust IDs:

   ```bash
   "${PYTHON}" "${REPOSITORY}/scripts/deepclust/retrieval/retrieve_nucleotides.py" \
     --input "${PROTEIN_IDS}" --output "${OUTPUT}" \
     --cache "${COMMON_CACHE}" --config "${CONFIG}"
   ```

   The bridge's task selection currently expects `metaclust_all_UPI...`;
   `--provider metaclust` alone does not enable bare UPI inputs. For bare IDs,
   follow the same source API procedure while preserving those IDs in results;
   do not silently rename them or claim the CLI supports them.
   `--mapping-only` does not invoke this bridge.
   The lower-level helper is
   `scripts/deepclust/providers/metaclust/metaclust_genbank.py`; it expects an
   existing provider task root and explicit `--root` and `--cache`, not an ID
   file directly. Inspect `--plan` before running unfamiliar configurations.
4. The bridge queries public IPG first, then protein `coded_by`, preserving
   their union. It accepts versioned NCBI-readable RefSeq/EMBL/USPTO references
   and PRF IDs. Reject IPG nucleotide placeholders such as `N/A`. Retrieve whole
   nucleotide records, not CDS slices. Preserve all returned parent links and
   identify gene-only records, transcripts and full genomic records accurately.
   PATRIC/SEED references use the exact BV-BRC feature and parent scaffold route
   described below. Existing annotated-AA checks do not translate nucleotides.
5. If automated links are absent, follow the actual remaining source references:
   - **WormBase/Ensembl:** use the exact referenced gene/transcript ID in the
     corresponding release GFF, follow its declared parent scaffold, and extract
     that full FASTA record from the same assembly/release. Reuse local GFF and
     annotated protein files first. Do not substitute a current assembly by
     guessing renamed IDs. Where a current reference is also supplied, retain it
     as a distinct verified occurrence with its own assembly context.
   - **PRF/patents:** inspect the original protein record, cited paper or patent
     sequence listing and its deposited INSDC references. Patent topic alone
     does not identify the organism of every comparison sequence. Follow the
     detailed verified investigation below; this is not a general automatic
     patent resolver. Small source disagreements need explicit user acceptance
     and must remain labelled as variants rather than exact mappings.
6. Stream the source genomic FASTA once per release/project for all requested
   scaffolds. Keep complete matching records, not a complete decompressed
   assembly. Preserve native scaffold names plus release/project provenance;
   names such as `scaffold9` are not globally unique. Verify exact requested
   headers, lengths, nucleotide validity and saved content fingerprints. Do not
   translate DNA or alter its symbols. Record any annotated-AA comparison as
   such, separately from the authoritative identifier relationship.
7. Publish via the existing `Cache` API in `scripts/deepclust/retrieval/retrieve_nucleotides.py` and `Store`
   API in `scripts/deepclust/retrieval/metadata_mapping.py`, including the
   appropriate provider/configuration scope. Store original protein and
   nucleotide IDs, full lengths, context kind, source URL, release/project,
   mapping evidence and full sequence. Mark an outcome complete only for the
   verified retrieval scope. Refresh consolidated tables/FASTA from the caches
   after active writers finish; do not overwrite a live worker's exports.
8. Report unmapped proteins separately from mapped records whose sequence
   retrieval failed. `metadata_only_adapter_unavailable` is an implementation
   gap, not a provider no-match. An inactive UniParc source reference is not proof
   that its historical nucleotide sequence is unavailable. State occurrence
   coverage explicitly; one recovered parent does not prove all releases checked.

Verified historical WormBase source template:

```text
https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/{RELEASE}/species/{SPECIES}/{PROJECT}/{SPECIES}.{PROJECT}.{RELEASE}.annotations.gff3.gz
https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/{RELEASE}/species/{SPECIES}/{PROJECT}/{SPECIES}.{PROJECT}.{RELEASE}.protein.fa.gz
https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/{RELEASE}/species/{SPECIES}/{PROJECT}/{SPECIES}.{PROJECT}.{RELEASE}.genomic.fa.gz
```

The verified Trichuris muris historical combination is `WBPS8`,
`trichuris_muris`, `PRJEB126`. These are evidence for that source, not defaults
for other UPI IDs. Discover the appropriate release from the actual reference
and source inventory. Historical findings and concrete accessions follow below.

## Verified investigation, failures and limits

Accession family: `Metaclust_…`.

Metaclust combines sources. A returned nucleotide record may be transcript rather than genomic DNA; preserve record kind and provenance. A single generic regex is not proof of every accession grammar. The initial adapter lacked source-specific maps; the later implementation section records the verified routes added. Remaining unmapped source IDs are still explicit.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Canonical workflow: [installation and retrieval](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md).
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
cross-reference stream, collects NCBI-readable protein references, and
queries public IPG before protein EFetch in batches of 20. It preserves the union
of IPG and `coded_by` links. Only exact versioned protein rows from IPG are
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
receipts, and per-contig task metadata. Historical worker launch and log files
are in the cache-layout audit, not in the shared provider cache. New
request-specific logs belong with the corresponding run output.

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
--inventory,--release,--token-file; live LOGAN presence uses --verify-http; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


## Current IMG acquisition policy (2026-11-09)

The temporary scaffold-only policy is superseded. The user authorized selected
whole-project downloads and persistent indexes for reuse. Pass the driver’s
explicit whole_project scope and all job/cache paths. Preserve existing cache.
The optional targeted-export route remains documented in docs/img-scaffold-retrieval.md.


## ID-only external entry point

The `scripts/deepclust/retrieval/retrieve_nucleotides.py` runs direct official INSDC mappings and the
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


## UniParc references outside INSDC (verified 2026-11-20)

Do not infer absence of nucleotide sequence from absence of RefSeq/EMBL
cross-references. Read both the exact UniParc entry and its complete paginated or
streamed source-reference list (`/uniparc/{UPI}/databases/stream?format=json`).
Preserve inactive references, versions and original protein IDs. The earlier
one-time RefSeq/EMBL-only filter missed WormBase/Ensembl, PRF and patent routes.

For WormBase ParaSite references, follow the exact gene/transcript ID to its
release's GFF and the original full genomic FASTA. Historical releases remain
under `https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/`.
WBPS8 contains the four original Trichuris muris IDs in this investigation;
WBPS19/Ensembl also contain three exact protein occurrences on TMUE_LG2.
Retain both release contexts. Names such as scaffold61 are assembly-scoped:
keep the original scaffold name, and namespace the FASTA export ID by release
and project. Do not infer a replacement ID from a historical name.

Ensembl `/lookup/id/{id}?expand=1;content-type=application/json` provides the
parent region and coordinates. `/sequence/id/{id}?type=protein` supplies the
annotated AA for comparison. These checks do not translate nucleotide sequence.
Stream the official genomic FASTA to retain full requested scaffolds only.
An NCBI assembly's display name can differ from WormBase's assembly label;
discover its FTP directory instead of constructing a path from that label.

For PRF, fetch the NCBI protein record and follow its cited paper to deposited
nucleotide records. For patents, EBI dbfetch's `epo_prt`, `kipo_prt`, and NCBI
patent-protein records expose patent number and sequence-listing number.
Read the figure/sequence-listing context and cited INSDC accessions. A patent
about one virus can contain comparison fragments from other viruses. An IPG
row whose nucleotide field is `N/A` is not a nucleotide link. Never infer a
nucleotide accession from the patent protein accession itself.

Compare the supplied AA with the provider's annotated protein, retaining the
fragment interval and every disagreement. The user explicitly accepted the two
small disagreements in this eight-record investigation: one I/L substitution
and two substitutions in the PRF record. Store them as accepted source variants,
not exact mappings; this is not an unrestricted identity threshold for future
requests. Preserve all nucleotide symbols unchanged. A complete deposited
L-gene record is still not a complete viral genome.

All eight inspected records now have nucleotide records: six exact source
relationships and two user-accepted source variants. Seven have full scaffold
or viral genomic context; UPI0000601522 has the original 7,818-nt L-gene record.
Full accessions, lengths, evidence, source URLs, and sequence checks are in
`S_fiordicum_UPI_investigation_20261120` in consolidated project evidence.
Common metadata and nucleotide caches retain these observations independently
of the batch. The specialized historical/patent investigation remains a recorded
one-time procedure, not an automatically implemented general patent resolver.

The reusable bridge now retains the complete source-reference inventory, includes
NCBI-readable USPTO/PRF protein references, ignores IPG N/A placeholders, and
unions public IPG with coded_by relationships. Twenty selected Metaclust and
ID-entry-point regression tests passed. The ID-only driver accepts the
persistent follow-up cache's retrieved outcome and preserves accepted-variant
reasons in exports. New unlinked patent/historical cases still require source
investigation; no general patent-to-genome inference was added.


## Five additional UniParc records (verified 2026-11-20)

The I_unifasciatus follow-up resolved all five UPI entries left by mapping-only
mode. That mode has no live Metaclust adapter: `metadata_only_adapter_unavailable`
is a workflow limitation, not a provider absence result. For UPI IDs, invoke the
existing full retrieval entry point with `genbank_bridge: true`, then follow any
remaining historical source references using this memo.

UPI0001F25A76 maps through ADQ43756.1 to HQ530153.1 (15,474 nt).
UPI00065EB2D4 maps through AKO90683.1/YP_009179212.1 to KT215610.1 and
NC_028362.1 (15,618 nt each). All are complete viral genome records.
The cached WBPS8 PRJEB126 protein annotations exactly match three more UniParc
sequences, and the release GFF establishes their original scaffolds:
UPI0005FEF9AA / TMUE_s0041003400 / scaffold41 (501,668 nt);
UPI000600BB1B / TMUE_s0109001000 / scaffold109 (262,113 nt);
UPI00060AA41A / TMUE_s0009016400 / scaffold9 (1,039,618 nt). The last has only
inactive source references, but the historical scaffold remains retrievable.
Stream the official WBPS8 genomic FASTA and retain complete requested records.
All six nucleotide records and five protein mappings were saved in the shared
sequence and metadata caches; no nucleotide translation was performed.
The result covers these verified source occurrences, not every release.

## FD contig project resolution: November 23, 2026

Do not equate an empty free-text JGI project-label search with a missing project.
For `metaclust_all_<portal>_FD_contig_..._<protein_suffix>`, the documented
`https://genome.jgi.doe.gov/portal/pages/dynamicOrganismDownload.jsf?organism=<portal>`
redirect identifies the JGI project. Read the returned exact `JGI_ID` query and
use the Data Portal advanced inventory query (`api_version=2`, `x=50`; x=100
returned HTTP 400). The existing `metaclust_jgi.py` parser accepts the separate
`.scaffolds.fasta` grammar only; it does not yet implement this FD route.

Verified redirects: AmaraimetP72IA01 → 1036162; Dee2metaT_27 → 1066403;
Dee2metaT_5 → 1066401; Dee2metaT_6 → 1066409; SwirhirootsSR2 → 1049132;
SwirhirootsSR3 → 1049136; SwirhisoilCB2 → 1049144. All seven inventories contain
one `final.contigs.fa` metatranscriptome assembly, totaling 4,994,461,668 bytes.
All were PURGED and absent from the local project cache. Project inventories and
aliases are now stored permanently in IMG_cache. A candidate contig substring
or encoded length is not a verified FASTA record; do not publish it as recovered.
The source context is assembled transcripts, not demonstrated genomic scaffolds.

Data Portal credentials and IMG browser cookies are separate. The renewed
credentials successfully retrieved an annotated protein file and the selected
scaffold. Source nucleotide assemblies being PURGED does not prevent direct
scaffold export. Do not request or download full assemblies for this route.

### FD protein sequence hash to official scaffold

Use `metaclust_img_mapping.py`, dispatched by the single
`scripts/deepclust/retrieval/retrieve_nucleotides.py` entry point when the Metaclust provider has
`img_mapping_config` set. See `config/metaclust-img-mapping.example.json`.
Supply the actual protein FASTAs, private token/cookie paths, shared hash and
mapping cache paths, and request/concurrency settings explicitly.

1. Resolve the portal to its exact JGI project and IMG taxon. Select the unique
   `.assembled.faa` from the official inventory; ambiguous selections are reported.
2. Stream the annotated protein FASTA, without retaining that file. Store every
   `(SHA-256, accession)` pair in a release-specific per-project SQLite index on
   VAST. The hash covers the unmodified amino-acid string after joining FASTA
   lines: retain case, X and terminal/internal stops. Do not apply NR hash
   normalization implicitly. Binary hashes occupy 32 bytes. The `proteins` table
   has composite primary key `(sha256, accession)` and `WITHOUT ROWID`, preserving
   multiple accessions with the same sequence. The `receipt` table records the
   project, source file ID, size, MD5, hash convention and record count.
3. Publish index completion only after the full source stream passes its official
   size and MD5 checks. An interrupted index is incomplete and cannot produce a
   reliable absence claim. A completed index answers future sequence-hash queries
   without another protein-file download. No full annotated protein FASTA needs
   to remain in the cache.
4. Hash each requested protein and retrieve all matching accessions. For each,
   check the official IMG gene-detail identity and taxon, follow its scaffold
   link, and verify that the scaffold's **Original Scaffold ID** exactly equals
   the original contig encoded in the supplied Metaclust ID. Also check its
   observed full length. Sequence identity alone is insufficient when duplicate
   proteins exist on different scaffolds. Do not infer a scaffold by removing a
   digit from the IMG gene ID.
5. Preserve the original Metaclust ID and the verified mapping in the permanent
   project metadata database, independently of the job directory. Mapping-only
   mode performs no nucleotide export; initial hash-index construction streams
   proteins, so it is not a network-metadata-only operation.
6. In full retrieval mode, export only the selected complete scaffold using the
   existing IMG direct-export action. Do not populate/read the cart, download a
   project assembly, trim to CDS, or translate DNA. Reuse the shared IMG scaffold
   sequence cache and the universal protein/nucleotide cache.

The verified example is AmaraimetP72IA01 protein with original contig
`contig_31_299584_length_537_multi_19_in_0_out_0`. An exact 179-aa match in
`61123.assembled.faa` identifies `Ga0008092_102435991`; the official gene link and
original-ID check identify scaffold `Ga0008092_10243599`, 537 nt. Direct export
retrieved this complete **transcript contig**, not a demonstrated genomic contig.

No-match means absent from the checked annotated protein-file release. It does
not establish deletion from IMG or absence of nucleotide sequence. Preserve the
source receipt, report the failure and continue other proteins. Do not substitute
similar sequences or another assembly. Original-ID scaffold search produced
false negatives for verified controls and is not the primary resolver.

The Zenodo OM-RGC TSV at https://zenodo.org/records/24029786 matches the already
indexed EMBL copy: 8,346,093,229 bytes, MD5
`74cb7a263ba785df918210b2ec4560fe`, 40,154,822 relationships. A full scan of its
indexed source GeneIDs found no Amaraimet, Dee2metaT or Swirhi labels. No duplicate
8-GB download is required. The original Metaclust release/source manifest is not
a complete substitute for checking current JGI portal redirects.

The seven-project validation streamed 12,833,854 source protein records and
retained 827,449,344 bytes of accession/hash SQLite indexes, instead of the
1,542,536,985-byte protein FASTAs. Full transcript contigs were retrieved for
AmaraimetP72IA01 (537 nt), SwirhirootsSR2 (702 nt), SwirhirootsSR3 (353 nt), and
SwirhisoilCB2 (7,372 nt). All three DeepDOM inputs remain absent from their
checked annotated protein files. Independent publisher Metaclust records confirm
those three supplied AA sequences exactly. This is a release/source discrepancy,
not evidence that the original proteins or nucleotides never existed.

A separate DIAMOND ultra-sensitive experiment streamed all 1,239,557
Dee2metaT_5 proteins against the supplied 78-aa protein as the single reference,
with E-value ≤10 and no coverage cutoff. It returned 25 hits in 100.75 seconds.
The strongest, Ga0073956_108926191, has 39.3% identity over 61 residues, bit score
53.9 and E-value 2.05e-14; it covers 78.2% of the supplied fragment and 8.3% of
the 733-aa project protein. E-values use a one-protein reference database and
are not directly comparable to the full DeepClust search. Similarity hits were
not inserted into the verified protein/scaffold map. DIAMOND 2.1.0 requires
`--query -` for this stdin stream; `/dev/stdin` failed a tiny positive control.
The complete source stream passed its published size/MD5 check. No full protein
FASTA was retained.
