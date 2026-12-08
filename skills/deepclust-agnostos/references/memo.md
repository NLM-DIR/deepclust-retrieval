# AGNOSTOS: current retrieval procedure and source limits

Place reusable source BLAST databases in the shared provider cache, grouped by
source sample; keep experiment inputs and results in the configured search output.
Do not create symbolic links or hard links in caches.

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

Reviewed 2026-11-09. Use live receipts for status; the consolidated numerical
results and dated investigations are in `data/project-evidence.json` and the
canonical project report. Earlier checkpoints remain in Git history and external
receipts, not as competing current instructions.

## Scope and authorization

AGNOSTOS provides published protein-to-gene-to-contig-to-sample relations.
Preserve exact identifiers, signs and terminal completeness suffixes. A mapping
or sample identifier does not supply the nucleotide sequence. Export full source
records, not CDS slices. Do not validate translations unless requested.

Official original-ID recovery and similarity candidates are distinct. The user
explicitly authorized same-sample HMP TBLASTN trials and the completed AWS HMP
batch. This does not authorize silently importing candidates as original parents,
substituting unrelated samples, or applying homology fallback to other sources.

## Code and persistent cache

Use the canonical repository's `scripts/deepclust/`:

- `agnostos_metadata.py`: checksum-pinned published source mappings.
- `agnostos_source_contigs.py`: exact original source-record extraction.
- `cache_release_files.py` and `inspect_release_cache.py`: release acquisition,
  component inventories, classified retention and owned-raw cleanup.
- `assembly_tblastn.py` and `assembly_tblastn_batch.py`: explicitly configured
  candidate searches against reusable nucleotide BLAST databases.

Cache: `${AGNOSTOS_CACHE}/`.

- `catalogue/`: immutable release inventories, contextual SQLite, CFDE HMP
  manifests, ENA relationships, provider probes and source checksums.
- `assets/`: verified original source assets reused by exact-ID extraction.
- `releases/12459056.v24/`: external config/policy, per-file download and
  inspection receipts, and retained metadata. Raw owned objects are removed only
  after successful retention; existing unrelated assets are preserved.
- `blastdb/HMP_AWS/<sample>/<source_md5>/`: validated BLAST databases and
  provenance. No full compressed/decompressed assembly FASTA remains after the
  authorized source cleanup. Selected full matching contigs belong in outputs.

Per-search inputs, mapping tables, task state and result FASTAs remain under the
explicit search output root. Reuse completed metadata scans and source indexes.
Never select the example search, source sample or job path inside script defaults.

## Published release and original-ID recovery

The complete pinned Figshare release is 12459056.v24,
https://doi.org/10.6084/m9.figshare.12459056.v24 . All release files were verified
and inspected. It contains proteins, clusters/profiles and metadata, not original
HMP/OSD/Malaspina nucleotide assembly bundles. Keep only policy-classified metadata,
protein headers and any independently verified DNA components; unclassified files
retain their raw source for review. Do not execute bundled analysis scripts.

The original-data archive (file 23066858) has published MD5
48a31fb687065f770bde4e4ecf855909 and six nested compressed mapping tables.
All example inputs mapped, but the table contents are identifiers, not DNA.
The retained contextual_data.db has source-specific contextual tables. Positive
IMG_HMP_ID values may assist project discovery; zero is a placeholder and must
never be submitted as project0. Project metadata is not a contig-ID crosswalk.

1. Resolve the exact published gene, contig and source sample/genome.
2. Group by original source asset and download each once.
3. Verify published size/checksum and full source-record identity.
4. Preserve all input rows and all supported links in mapping exports; label
   unresolved source access or identity separately from confirmed absence.

Source routes:

- **Tara:** exact `{sample}.assembly.tsv.gz` under
  https://ocean-microbiome.embl.de/data/TARA243.AssemblyGenePrediction/ . Select
  ContigID/Sequence, not the gene table. The published MD5 is for the uncompressed
  TSV; validate the whole table before publishing extracted records.
- **GTDB / NCBI genomes:** exact versioned genomic FASTA and assembly report;
  UBA inputs use the checksum-verified release 86 bacterial/archaeal bundles at
  https://data.gtdb.ecogenomic.org/releases/release 86/86.0/ . Resolve official
  Sequence-Name/accession aliases. Normalize an isolate prefix only when the
  same assembly report declares it; arbitrary suffix matching is unsafe.
  Streaming tar readers must not seek and must accept `.fsa` members. All prior
  GTDB mapping/archive-reader failures in this input were repaired.
- **GOS:** CyVerse project26, `CAM_PROJ_GOS.read.fa`, under
  https://data.cyverse.org/dav-anon/iplant/projects/imicrobe/projects/26/ . These
  are original Sanger reads. Reject malformed concatenated headers and never
  label these recoveries full assembly contigs.

Use explicit `--root`, `--cache` and optional `--source-manifest` as shown by
current `--help`; the manifest supplies source,sample_id,url,format,md5. It is not
permission to treat a newer assembly as the original.

## HMP: published files, working alternatives and blocked services

The AWS Registry archive is the public `human-microbiome-project` bucket in
us-west-2, distinct from `hmpdcc`. Its HHS/HMASM/PGAs/ and nested HMASM/PGAs/
listings supply the older SOAP collection. Its README describes690 first-phase
QC-passed samples; AGNOSTOS describes1249 HMP metagenomes. Absence from that AWS
collection does not mean a sample was never assembled.

The complete available same-sample AWS batch was searched. BLAST databases are
cached, full matching scaffolds exported, and compressed source assemblies
removed after validation. Candidates and full-query identical alignments remain
separate from official parent mappings. Exact native contig identifiers did not
match in the initial SRS011061 source test; do not guess a numeric crosswalk.

All samples missing from the old AWS inventory have HMASM2 file entries in the
preserved CFDE manifest. HMASM2 is IDBA-UD and distinct from SOAP. File names,
MD5/SHA256 and DRS IDs are retained in
`catalogue/HMP_missing_143_HMASM2_manifest_20261109.tsv`.

Current service checks:

- `https://www.hmpdacc.org/hmp/` and its download-instructions HTML still load.
  The exact root `https://www.hmpdacc.org/` serves unrelated casino content in
  direct and web requests; do not interpret its HTTP200 as a data service.
- The Aspera page specifies DCC credentials at aspera.hmpdacc.org. ascp is
  installed, but that host and aspera.ihmpdcc.org are NXDOMAIN from local,
  Google and Cloudflare DNS. No credentials were tested or transfer attempted.
- HMP support's March 26, 2026 reply says the portal is retired and AWS CLI is the
  access route: https://github.com/IGS/portal_client/issues/33#issuecomment-4131271886 .
  Migrated paths/filenames can differ from HTTPS manifests:
  https://github.com/IGS/portal_client/issues/30#issuecomment-2576335639 .
- The exact parent S3 listing and all three exact support-published community/
  functional profile objects return403 AllAccessDisabled. The root cause, such
  as billing/account suspension, has not been established. Changing a filename
  or asking for DCC credentials does not resolve the tested listing failure.
- CFDE preserves the HMP metadata package. Its inspected DRS handler proxies
  drs:// file records to upstream services. No independent HMP sequence copy was
  verified; the checked Workbench route returns500 and original DRS fails DNS.
- GutCyc Figshare collection 3283562 contains418 articles and only SRS011084 among
  these missing samples. Article 3478331.v1/file 5474585 lists a254354721-byte ZIP,
  supplied MD5 84dcc91b76d57ce4cb057e2b84f9e07e. Canonical/API file downloads
  return404 EntityNotFound:file; versioned article download returns204 empty.
  A second GutCyc file also returns404. No ZIP contents or input/ FASTA were
  inspected. Metadata existence is not verified payload availability.
- A public audit of 223 CyVerse iMicrobe project root indexes found no suitable
  HMP assembly mirror. That limited scan is not a global absence claim.
- A2025 third-party Filecoin application claims HMP preservation. No required
  filename-to-content-CID index or independently retrievable assembly was found.
  Keep this an unverified lead; no contact or transfer was made.

## ENA discovery for future missing SRS batches

Query `result=analysis` at https://www.ebi.ac.uk/ena/portal/api/search using
**secondary_sample_accession** for SRS/ERS/DRS IDs. `sample_accession` instead
expects the primary BioSample accession; querying it with an SRS ID can falsely
return no records. Keep all versions and official sample/run links. Filter
SEQUENCE_ASSEMBLY and FASTA products; REFERENCE_ALIGNMENT BAMs are not assemblies.
An empty API response is meaningful only after HTTP/header/query validation and
complete pagination or uncapped enumeration. A portal404 is not global absence.

The completed missing-sample scan found working alternative assemblies for
SRS011084/ERZ28576781, SRS011115/ERZ28577622, SRS017007/ERZ28579392 and
SRS147126/ERZ28598373. The selected2025 metaSPAdes files retain scaffolds>=500nt;
these are not verified original AGNOSTOS assemblies. HTTP206 byte-range probes
verified readable gzip endpoints, not whole-file checksums. The full files have
not been downloaded. Candidate manifest:
`catalogue/HMP_missing_ENA_preferred_candidate_assemblies_20261109.tsv`.

For SRS147126, the official HMP BioSample is SAMN00146343. ERR1474612 links to it
and names Root.SRS147126_female_filtered_[12].fastq.gz. A different study title
must not override those sample/run relationships. Other returned versions include
partial/dark-contig subsets; preserve that product scope.

## OSD and Malaspina

OSD metadata and raw-read resources remain available at the VLIZ portal and
PRJEB8682; the documented individual SPAdes assembly host mb3is.megx.net fails
DNS. The ENA analysis inventory tested for that project was empty; that is not
proof of absence from every archive.

Malaspina companion metadata/BioStudies S-BSST457 remain available. The checked
PRJEB40454/PRJEB52452 assets are newer MEGAHIT products; AGNOSTOS describes116-sample
RAY-Meta assemblies. A shared sample label does not establish the original
contig mapping. No official RAY-to-newer-contig crosswalk was found.

## Evidence and restart

For a cleaned shared-search subset, intersect the exact requested accessions with
the preserved AWS coverage, HMASM2 file and ENA alternative manifests, plus the
completed HMP alignment table. Do not reuse all-expansion denominators. Require
full query endpoints and alignment length as well as 100% identity before calling
an existing HSP full-query identical; rounded coverage alone is insufficient.
Even that match remains candidate evidence for original-parent identity. Keep
GOS read recoveries outside assembled-contig totals. The reusable read-only
`analyze_shared_retrieval_gaps.py` and evidence entry
`Shared_search_first_three_gap_analysis_20261112` preserve the current partition.

The example's authoritative task counts, completed release inventory, HMP AWS
candidate search, missing-sample manifests and web probes are distinct records
in `data/project-evidence.json`. Their full input/config/output fingerprints and
completion receipts remain in the VAST output/cache directories. Keep original
inputs and successful results when resuming. No new translation audit, source
reassembly, external email or speculative parent replacement was performed.


## Test documentation maintenance

When provider tests are added or changed, update the shared validation description
and rebuild its PDF in the same change. Follow the test documentation and PDF
updates section in the shared batch contract; describe actual checks and their limits.

## SMAGs-v1 exact metadata adapter

Use `scripts/deepclust/providers/agnostos/smags_metadata.py --config CONFIG` with `config/smags-metadata.example.json` to cache and index the official combined GFF. The compressed archive remains under the configured AGNOSTOS cache's `assets/`; the SQLite index is configured under `catalogue/SMAGs-v1/`. It stores exact mRNA IDs, contig IDs, feature start/end and strand, with a completion marker and resumable committed line checkpoint. Do not unpack the complete GFF to disk or treat a feature end as contig length. Source URL, release, size and published MD5 are external configuration; provenance and completion receipts identify actual files.

For AGNOSTOS `mRNA.TARA_…_assembled_CDS` IDs, set `providers.agnostos.smags_index` in the main `scripts/deepclust/retrieval/retrieve_nucleotides.py` configuration. Mapping-only mode reads the index in batches. Set `providers.agnostos.sequence_cache` to the permanent `protein_nucleotide.sqlite` when verified full lengths are required from prior retrievals. Without a cached record, a valid contig relationship is returned with `length_unresolved`, not a false source-absence claim.

Full retrieval also requires `prepare_metadata: true` and the explicit provider cache. It passes `--smags-index` to `agnostos_metadata.py`, skips the unrelated original-data archive for an all-SMAGs request, and retrieves exact full FASTA records through the existing source-contig exporter. Requested mappings and sequences persist in the common caches. Mapping mode preserves multiple contigs for one gene; the legacy full exporter flags ambiguous parents for that protein instead of choosing. The original AGNOSTOS GTDB and other source routes remain available. The automated ID grammar does not yet handle direct `SMAGs_` labels or generic SAG gene names.

For direct DeepClust `SMAGs_TARA_...` accessions, preserve the original protein ID and look up the publisher's exact `mRNA.` plus the ID after its `SMAGs_` source prefix in the `links.gene_id` column of the completed SMAGs-v1 SQLite index. Verify the returned source scaffold and feature coordinates; do not choose silently if multiple records match. The official per-genome GFF is `https://www.genoscope.cns.fr/tara/localdata/data/SMAGs-v1/Genes/GFF/GENOME.gmove.gff`, and the genome's full contig FASTA is `https://www.genoscope.cns.fr/tara/localdata/data/SMAGs-v1/Contigs/GENOME.fa`. Stream that FASTA and extract the exact GFF scaffold, retaining the complete sequence and provenance in the common cache. Do not replace it with the annotated feature or infer a relationship from sequence similarity. Four direct IDs were verified against the published GFF and their complete scaffolds recovered; lengths were 3,833, 2,938, 3,423 and 18,016 nt. Until direct-ID parsing is implemented and tested in the adapter, this is a verified retrieval procedure, not an automated adapter capability.

Official files: https://www.genoscope.cns.fr/tara/localdata/data/SMAGs-v1/ (combined GFF, `Genes/GFF/`, `Contigs/`). The four first-day Tara AGNOSTOS proteins were mapped and their full contigs recovered. See the canonical report and consolidated `SMAGs_GFF_retrieval_20261120` evidence for measured counts, lengths and fingerprints. Do not relabel an unavailable adapter as a deleted protein or unavailable source assembly.
