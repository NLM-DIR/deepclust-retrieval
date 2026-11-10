# AGNOSTOS: procedure and investigation memo

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

Published gene/contig mapping implemented; source nucleotide recovery remains conditional for HMP, OSD and Malaspina.

## Local implementation and cache

Cache: `/netmnt/vast01/cbb01/tolstoy/AGNOSTOS_cache`.

Scripts:
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/agnostos_metadata.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/agnostos_source_contigs.py`

Legacy run source key: `agnostos`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

1. Download/reuse Figshare original-data archive, verify published MD5, then read all six nested source mapping tables.
2. Convert only the documented DeepClust/source prefix separator. Preserve full gene IDs, signs and terminal completeness suffixes. Join exact gene -> contig -> sample/genome.
3. Group hits by original source asset and fetch each asset once. For Tara use exact sample assembly TSV; for genome sources use the versioned full assembly FASTA; for GOS retain original Sanger reads as a distinct output kind.
4. Validate source size/checksum and exact complete record IDs before exporting. Preserve every hit row and source sample to prevent short-ID collisions.

```bash
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/agnostos_metadata.py --root /path/to/run/nucleotide_by_db
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/agnostos_source_contigs.py --root /path/to/run/nucleotide_by_db --wait-metadata
```

Use `--source-manifest` for independently verified source/sample URL overrides (TSV columns `source,sample_id,url,format,md5`). Run long jobs under nohup; coordinate the source worker lock.

## Verified investigation, failures and limits

Archive: Figshare file 23066858, 4115594219 B, MD5 48a31fb687065f770bde4e4ecf855909. All 4923 proteins in the example run mapped, producing 4925 original hit rows. Mapping tables contain identifiers, not nucleotide sequences. The last source retrieval pass had 3231 downloaded, 1657 needing verified source assembly, and 35 source-contig-not-found. These dated counts are not a promise of complete source coverage.

Tara: use `{sample}.assembly.tsv.gz` with `ContigID` and `Sequence`, not a gene table. Published MD5 hashes the uncompressed TSV. Validate the full table before publication. Genome GCA/GCF sources: use exact versioned assembly directory, `_genomic.fna.gz` and `md5checksums.txt`. GTDB UBA genomes use release86/86.0 bacterial/archaeal UBA bundles. Preserve genome identity with short scaffold names.

GOS originals: CyVerse project26 `CAM_PROJ_GOS.read.fa`, 21029114037 B, full_original_sanger_read. Do not label them assembled contigs. Checked per-sample exports had malformed concatenated headers and were rejected. A separate GOS assembly exists but no verified original read-to-scaffold layout was found; do not align reads to invent that mapping.

HMP: original S3 returned AllAccessDisabled. Newer ENA assembly for SRS018791 used NODE IDs incompatible with original AGNOSTOS IDs. A sequence-remapping feasibility test was rejected by the user and never imported. Do not use newer assemblies or sequence searches as fallback. The CFDE package retained original names, collection IDs, checksums and DRS IDs for all 385 requested HMP samples. `catalogue/HMP_original_assembly_manifest.tsv` has 627 candidates (~25.8 GB); `HMP_original_product_manifest.tsv` has 1706 assembly/annotation products. These manifests are discovery evidence, not downloaded FASTAs or an old-to-new crosswalk. Distinguish hmasm1 SOAPdenovo and hmasm2 IDBA-UD. Original DRS access remains unresolved; some annotation GFF products may embed FASTA but require inspection. OSD/Malaspina original source URLs remain unresolved.

Persistent assets include metadata receipts, source_download_plan.json, retrieval_policy.json, catalogue/HMP_mapping_investigation.json, and source checksums. Run exports include bulk_source_mapping.tsv, hits_with_source_mapping.tsv and bulk_source_mapping.complete.json. Terminate only a verified worker/process group when restarting a curl transfer; preserve partials and file locks.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Historical combined investigation: `/home/tolstoy/LOGAN.dir/scripts/deepclust/NUCLEOTIDE_RETRIEVAL.md`.
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://ndownloader.figshare.com/files/23066858
- https://ocean-microbiome.embl.de/data/TARA243.AssemblyGenePrediction/
- https://data.gtdb.ecogenomic.org/releases/release86/86.0/
- https://data.cyverse.org/dav-anon/iplant/home/shared/imicrobe/projects/26/
- https://cfde-drc.s3.amazonaws.com/HMP/C2M2/2022-06-20/HMP_C2M2_2022-06-20_datapackage.zip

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
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`/home/tolstoy/LOGAN.dir/scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; LOGAN presence needs --catalogue; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


### 2026-11-09: exact NCBI contig aliases and unresolved-source partition

All 35 prior source_contig_not_found tasks were GTDB-derived and are now
recovered: 17 through exact assembly-report Sequence-Name to GenBank/RefSeq
accession/version relations, 18 by normalizing only the same report-declared
`# Isolate: UBA…` prefix on contig_N. Names are scoped to the exact versioned
assembly; arbitrary suffix matches are not accepted. Full cached FASTA records
were retained, with all 35 links / 29 unique saved records checked for length
and sequence SHA256. No translation or protein sequence matching was performed.
Production now has 3,266 downloaded / 1,657 unresolved proteins.

Remaining partition: HMP 1,470 proteins / 385 samples; Malaspina 92 / 33;
OSD 81 / 43; GTDB 14 / 7 genomes. The GTDB 14 failed with `_Stream` lacking
`seekable` when TextIOWrapper wrapped a streaming tar member; use the codecs
text reader, now regression-tested. Both UBA bundles are cached. An isolated
original-ID inspection recovered one candidate parent, not all 14; do not call
these missing downloads or claim that the full retry has completed.

Fresh HMP probes: advertised original S3 object returns 403 AllAccessDisabled;
drs.hmpdacc.org fails DNS. HMP SOAPdenovo originals must not be replaced by
IDBA-UD products. OSD official guide points to original per-sample SPAdes files
on mb3is.megx.net, currently failing DNS. AGNOSTOS methods describe 116-sample
Malaspina RAY-Meta assemblies; the later 58-sample MEGAHIT coassembly is not an
original parent substitute. Original AGNOSTOS source documentation is at
https://github.com/functional-dark-side/functional-dark-side.github.io/blob/master/data.md
and OSD guidance at https://github.com/MicroB3-IS/osd-analysis/wiki/OSD-assemblies .

Live investigation receipts: nucleotide_by_db/agnostos/investigation_20261109/;
exact_alias_recovery.complete.json and isolate_alias_recovery.complete.json.
Summary and fingerprints are in data/project-evidence.json under
agnostos_contig_identifier_recovery_20261109. Preserve the pre-recovery SQLite
backup and all source files. The generic resolver now reads official NCBI
assembly-report aliases and supports streamed tar members without seeking.


### 2026-11-09: all remaining UBA/GTDB cases recovered

The retry recovered all 14 UBA proteins from seven genomes as 13 full contigs,
using only the two existing MD5-verified release86 archives. In addition to
the streaming text-reader error, the tar member filter skipped `.fsa` FASTA
files. Add `.fsa` to the supported FASTA extensions; the fixture now exercises
an uncompressed `.fsa` member inside a streamed tar.gz archive. All saved
lengths and SHA256 values were checked; no translation or sequence matching.
All 183 GTDB-derived inputs are recovered. Production now has 3,280 downloaded,
1,643 unresolved proteins and 3,255 distinct nucleotide records (including
original GOS reads, which must not be labelled assembly contigs).

Only HMP 1,470/385 samples, Malaspina 92/33 and OSD 81/43 remain. Fresh HMP
checks: S3 AllAccessDisabled, legacy DRS DNS failure, portal API HTTP403. The
MPI MicroB3 website responds but tested OSD assembly paths return HTTP404;
mb3is.megx.net fails DNS. The apex megx.net website serves unrelated content,
not a verified mirror. The ENA analysis inventory for PRJNA330770 returns a
header with no rows; this does not prove original Malaspina assemblies absent
from every archive. Continue discovery of original RAY-Meta assets, not later
MEGAHIT replacements. Keep original source/sample distinctions.

Receipt: investigation_20261109/UBA_recovery.complete.json under the run's
agnostos directory. Read-only source probes are cached in AGNOSTOS_cache/catalogue
as other_sources_refresh_20261109_*.json and osd_alternate_host_probe_20261109_*.json.
Consolidated evidence: agnostos_UBA_archive_recovery_20261109. Previous 14-case
pending status above is historical and superseded by this completed retry.


### 2026-11-09: working HMP HTML versus unavailable services

The user supplied https://www.hmpdacc.org/hmp/ . A direct live GET returns
HTTP200 with the HMP1 archive page. Its Download Instructions page at
/hmp/resources/download/ also returns HTTP200 and documents authenticated
ascp downloads from aspera.hmpdacc.org using a DCC username/password. Both
aspera.hmpdacc.org and aspera.ihmpdcc.org fail DNS resolution here. No live
Aspera transfer or credential validation was possible; do not ask for credentials
as though that alone would repair this endpoint. The remote original assembly
path is not verified.

The legacy browser and portal HTML/JavaScript are retrievable, but that does
not prove their backends work. The portal app's fetch_config() explicitly GETs
/api/custom; this returns HTTP404 HTML on the same host. The old search script
uses /ajax/node-counts-default.php, also HTTP404 HTML. Cached exact HTML/JS
and backend response probes are in AGNOSTOS_cache/catalogue under
hmpdacc_hmp_live_20261109.json, hmpdacc_live_routes_20261109_*.json,
hmpdacc_live_js_20261109_*.json and hmpdacc_live_backend_20261109_*.json.

Provenance correction: the S3 directory ssasm_2012 was obtained from the
search engine indexed HMPDACC data.php page; live requests to ihmpdcc.org
data.php timed out. The example complete object URL was constructed using
a preserved CFDE filename, not obtained from a successful bucket listing.
Neither that URL nor its precise key is verified. An independent anonymous
bucket-prefix listing returns HTTP403 AllAccessDisabled. This is an access
result, not evidence that an individual object exists at the constructed key.


### 2026-11-09: full release, HMP mirror and LOGAN preflight

The user explicitly authorized downloading the entire AGNOSTOS release and then
retaining metadata and nucleotide sequences while removing its bundled analysis
code/components. The pinned Figshare release is 12459056.v24 (35 files,
295,038,812,044 bytes). The 4,115,594,219-byte original-data archive was already
cached and checksum-verified; a complete member audit confirms exactly six
compressed source/sample/contig/gene tables and no nucleotide FASTA. All 4,923
requested proteins have identifier mappings. Release docs describe protein
clusters/profiles/annotations; do not promise a nucleotide bundle before inspection.

The new full-release download and retention workers run detached under nohup in
AGNOSTOS_cache/releases/12459056.v24/. Explicit config.json pins URLs, sizes,
publisher MD5s, concurrency and existing-file reuse; retention-policy.json defines
kept metadata/DNA and documented protein/profile/code components. Source scripts:
cache_release_files.py and inspect_release_cache.py. Examples are in config/.
Each object has download.complete.json and inspection.complete.json, or an explicit
review/error receipt. Retained metadata/DNA have SHA256 inventories. Protein FASTA
headers are retained separately; amino-acid payloads are discarded. Unknown assets
retain their raw source for review. Only owned raw bytes under this release job
are removed after successful inspection/publication. The older shared cache is
not pruned. Do not claim completion from the downloader alone: inspect retention
receipts, unknown components, failed files and the final file count.

HMP stewardship: NIH records Common Fund support in 2007-2016 and calls its
program site an archive; no verified recent per-service shutdown notice was found.
NCBI projects remain: PRJNA43021 (umbrella), PRJNA28331 (microbial reference
genomes), PRJNA43017 (metagenomes), PRJNA48479 (production). SRS011061 maps to
SAMN00032498 and run records, but the tested Datasets BioSample query returned
no assembly; that is not a global absence check. Isolate genomes and later MAGs
are not substitutes for original HMP metagenome scaffolds.

A working official AWS Registry bucket is human-microbiome-project (us-west-2),
independent of disabled hmpdcc. Complete HHS/HMASM/PGAs/ and
HHS/HMASM/HMASM/PGAs/ listings contain 242 requested samples / 888 proteins,
7,804,998,409 bytes; listed sizes/ETags match preserved CFDE MD5s. The other
143 samples / 582 proteins are absent from these inventories, not every archive.
One SRS011061 scaffold archive was actually downloaded, MD5 verified, and fully
scanned (132,010 records). Native names SRS011061_WUGC_scaffold_N differ from
AGNOSTOS names SRS011061-118 etc.; no literal requested IDs matched. Header
correspondence still needs to be established. Do not call all 888 recovered,
or all 242 payloads downloaded/verified. Evidence is in catalogue/HMP_AWS_*.json.

The user separately authorized two HMP protein -> sample/run -> LOGAN -> TBLASTN
trials. Initial samples SRS011084 and SRS011115 each have four single-sample WGS
runs, all lacking both LOGAN objects. Expanded availability checks covered six
samples / 16 runs: no contig objects; fifteen lacked unitigs; SRR8391862 had a
55-byte unitig zstd object that decompresses to zero bytes. No TBLASTN was launched.
This is preflight unavailability, not a negative protein alignment. Keep all
ENA mapping rows; a sample may have several runs. merc_logan_tblastn.py now accepts
explicit --sra-accession for arbitrary original protein IDs, refusing a conflicting
encoded MERC/SRC run. Reuse validated LOGAN DBs, stream construction and remove
owned temporary inputs after validation as before. Trials/receipts are under
nucleotide_by_db/agnostos/logan_trials_20261109/.

OSD: current VLIZ portal and OSD2014 metadata return HTTP200. PRJEB8682 lists
467 runs (150 WGS / 317 amplicon), but its tested analysis-file inventory has
no rows. Original individual SPAdes download host mb3is.megx.net fails DNS.
Malaspina: companion site and BioStudies S-BSST457 API return HTTP200; 14
files are advertised. PRJEB40454 has two analysis records; PRJEB52452 has 152
analysis records, representing 24 of our 33 sample labels. These newer MEGAHIT
assets do not establish original 116-sample RAY-Meta parents. Both datasets have
live resources; neither an active portal nor raw-read access proves access to
the exact AGNOSTOS assembly version. No OSD/Malaspina proteins newly recovered.

The PDF and consolidated evidence now distinguish acquisition, original-ID mapping
and exploratory similarity tests. All figures retain their dated units/scope.


Full-release component inspection recovered contextual_data.db (806,912 bytes),
now cached as catalogue/AGNOSTOS_contextual_data.sqlite. It has six contextual
tables: OSD_contex, Malaspina_contex, GOS_contex, contextual_data_all, TARA_contex,
and HMP_contex. HMP_contex contains 1,249 samples including all 385 requested
ones. Only 242 requested rows have positive IMG_HMP_ID values; 143 are zero
placeholders and must not be submitted as IMG project 0. The positive subset
exactly equals the 242 AWS-listed requested samples. OSD_contex additionally
provides ENA/BioSample identifiers. No nucleotide table was identified in this
schema. Preserve this searchable metadata; a project/sample relationship still
does not establish the AGNOSTOS-to-original-scaffold identifier crosswalk.

Header gzip compression level is externally set to 1 in retention-policy.json.
The inspection worker was restarted alone to apply it; downloading continued.
New cleanup writes a durable complete inventory before unlinking owned raw
assets, and resume can finish an interrupted authorized cleanup. Unknown files
retain their source for review. Job status is separate from verified scientific
retrieval counts, which remain 3,280 recovered / 1,643 unresolved.


### 2026-11-09: full release finished and authorized AWS HMP TBLASTN

All 35 / 295,038,812,044-byte Figshare release files are verified and inspected:
zero errors/review cases, 67 retained metadata files / 120,694,445,596 bytes, no
source nucleotide assemblies. The MMseqs seqDB dbtype is 0 (protein); profile
dbtype is 2. All 34 owned raw assets were removed after retention; the earlier
original-data metadata archive remains. The full release does not supply missing
HMP/OSD/Malaspina original nucleotide assemblies.

The user now explicitly authorizes HMP protein similarity searches against the
AWS HMP assemblies, using the LOGAN method: stream bzip2 into makeblastdb, run
blastdbcheck -full, cache DB/provenance only, remove named compressed assembly
after validation, search proteins and extract full matching records via blastdbcmd.
Scripts: assembly_tblastn.py and assembly_tblastn_batch.py; explicit job/release/
runtime settings are in external config.json; config/assembly-tblastn.example.json
is a template. TBLASTN is the requested translated search; no separate translation
validation is performed. Code 1 is explicitly recorded. Similarity candidates do
not become official original parent mappings automatically.

SRS011061 first test: 7/7 proteins have candidates, 19 HSPs / 10 distinct full
scaffolds (11,164 nt); only one has full-length 100% identity (166 aa). Search
0.875 s, DB build/validation 8.674 s, total 9.941 s. Other best alignments:
100% identity at 86,98,69,68,58% coverage and 73.043% identity at 78% coverage.
The compressed 26,014,986-byte source was removed after DB validation; no full
assembly FASTA was written. First trial receipts are under nucleotide_by_db/
agnostos/hmp_aws_tblastn_20261109/SRS011061/.

The all-HMP batch is running under nohup, root agnostos/hmp_aws_tblastn_all_20261109,
4 samples concurrently, 8 TBLASTN threads/sample. Its external config pins 242
AWS assembly sources covering 888/1470 proteins and reuses the SRS011061 result.
582 proteins / 143 samples lack a scaffold file in the checked two AWS inventory
prefixes: this is not a download denial or global archive absence. Example:
AGNOSTOS_HMP_SRS011084-1715_+_5470_7275_orf-4|-. Missing rows are retained in
unavailable_in_aws_inventory.tsv. Merged candidate tables retain sample IDs; merged
FASTA IDs use sample|contig to avoid cross-sample collisions. Check live status
and complete.json before reporting final batch counts. Reuse receipts validate
output checksums. Existing identifier-based recoveries remain 3280/4923.


### 2026-11-09: all available HMP AWS assemblies searched

Completed 242 sample jobs / 888 proteins in 911.987 s, zero failures. Candidates
for 776 proteins, no qualifying match for 112; 215 proteins have a single HSP
with 100% identity, qstart=1, qend=qlen and alignment length=qlen. There are 2,518
HSP rows and 1,653 sample-scoped full records / 12,140,502 nt. All extracted
lengths match BLAST slen. Cached database bytes: 10,833,315,568; none of the
242 compressed assembly inputs remains. Official parent-recovery counts are
unchanged. Batch output includes alignments.tsv, full_matching_contigs.fna and
protein_status.tsv (all 1470 inputs, including unavailable assemblies and no-hits).
The 582 proteins / 143 samples absent from the two AWS scaffold inventories
are not proven globally inaccessible. AGNOSTOS data.md explicitly describes
1249 HMP metagenomes, but HHS/HMASM/README.txt describes 690 QC-passed samples
from the first WGS phase. This establishes different collection scopes, not
a per-sample omission diagnosis. Both documents are saved under catalogue/.
The user now requests investigation of assembly locations for the 143 missing
samples; do not substitute raw-read reassembly or another sample silently.
CI 42722563518 passed after the BLAST integration fixture was made independent
of machine-installed taxdb; both LOGAN and AWS tests share tests/blast_fixture.py.


### 2026-11-09: locating assemblies for the 143 missing SRS samples

All 143 / 582-protein samples absent from the old AWS scaffold inventory have
HMASM2 .fna.bz2 entries in the preserved CFDE manifest: 143 files / 7,407,004,931
bytes, with MD5/SHA256/DRS identifiers. Filtered manifest is
catalogue/HMP_missing_143_HMASM2_manifest_20261109.tsv. These are the IDBA-UD
collection, distinct from SOAPdenovo HMASM. The advertised ssasm_2017 bucket
prefix still returns403 AllAccessDisabled; drs.hmpdacc.org fails DNS. The tested
flat S3 object key was constructed from a filename plus published prefix; its
exact placement is not independently verified. Do not claim authentication
would fix these failures or that absence in the old AWS collection means
the sample was never assembled.

ENA discovery lesson: SRS accessions must be queried with
secondary_sample_accession, or map them to BioSample and query sample_accession.
A query sample_accession="SRS011084" returned no rows although assemblies exist.
Request analysis_accession,sample_accession,secondary_sample_accession,
study_accession,analysis_title,analysis_type,submitted_ftp,submitted_md5,
submitted_bytes,first_public,last_updated from result=analysis. Query OR batches
of25 sample IDs, preserve every version, URL and response, and reject HTTP/
header failures instead of counting them absent. These trials used limit100000
and none reached it; reaching a response cap must trigger pagination/splitting.
Keep only SEQUENCE_ASSEMBLY for an assembly inventory; BAM REFERENCE_ALIGNMENT
records are not nucleotide assembly files.

The completed143-sample scan found94 analyses for47 samples:87 alignment BAMs,
7 sequence assembly records for4 samples. Alternative full assembly download
endpoints work for SRS011084/ERZ28576781, SRS011115/ERZ28577622 and
SRS017007/ERZ28579392 (PRJEB103269, TPA of HMP PRJNA48479); also
SRS147126/ERZ28598373 (PRJEB103300, TPA of PRJEB14383). Together these cover
19 requested proteins. The selected2025-12-31 metaSPAdes files retain scaffolds
>=500 nt. They are not verified originals. All7 FASTA URLs returned206 for
bytes0-1023 and gzip magic; full checksums are advertised but not yet verified
by a complete download. Candidate manifest and probes are catalogue/
HMP_missing_ENA_preferred_candidate_assemblies_20261109.tsv and
HMP_missing_ENA_assembly_download_probes_20261109.json.139 samples have no
sequence assembly from this direct sample-linked ENA scan, not proven global
absence. No new TBLASTN or production recovery import was performed.

SRS147126 provenance: SAMN00146343 is an HMP female saliva BioSample.
ERR1474612 explicitly links to that sample and names input reads
Root.SRS147126_female_filtered_1.fastq.gz and _2.fastq.gz. Its MGnify assembly
has a misleading Philippines oral study title; do not discard the official
sample/run chain based only on project title. Retain source/version distinctions.

Independent mirror audit checked223 live CyVerse iMicrobe project root indexes,
zero request errors. Only project30 was explicitly HMP; the2015 metadata shows
legacy16S data rather than the sought assemblies. No suitable mirror identified
within that scope. The iMicrobe API has a TLS hostname mismatch; old HMP FTP/
download hosts fail DNS. Three legacy MGnify sample/assembly routes returned404
HTML: treat as route/service failure, not sample absence. Audits and API responses
are cached in catalogue/, and consolidated stats are in data/project-evidence.json
under HMP_missing_assembly_locations_20261109. No external support email sent.

The exact user-supplied AWS CLI command was also run: `aws s3 ls s3://hmpdcc/hmp1/hhs/microbiome/wms/analysis/assemblies/single_sample/ --no-sign-request`. Exit254, ListObjectsV2 AllAccessDisabled. Both the parent prefix and ssasm_2017 public listing fail; this is not a missing local AWS credential. Receipt: catalogue/HMP_exact_parent_AWS_CLI_probe_20261109.json.


### 2026-11-09: web hints, Aspera, CFDE and GutCyc independently checked

User-supplied claims of independent CFDE/GutCyc nucleotide mirrors were tested.
GutCyc collection3283562 has418 articles; only SRS011084 overlaps the143 missing
HMP samples. Article3478331.v1 / file5474585 catalogues SRS011084.zip,254354721B,
supplied MD5 84dcc91b76d57ce4cb057e2b84f9e07e. Both ndownloader.figshare.com and
figshare.com/ndownloader, plus the official API download redirect, return404
EntityNotFound:file. Versioned article download returns204 with no archive.
A second control GutCyc article3478592/file5474837 also returns404. No ZIP bytes
were downloaded; input/contig FASTA contents cannot be confirmed from metadata.
Do not repeat the claim that a nucleotide input/ is verified or that a public
Figshare metadata page establishes a working payload download. These observations
do not prove permanent deletion; provider diagnosis remains necessary.

CFDE has HMP metadata and historical DRS IDs, already cached. Its open-source
DRS object handler at commit840d7f0941f416bfbca0499c6326c989cb9fcd87 proxies file
records whose access URLs use drs:// to the upstream DRS server. The checked
HMP Workbench DRS endpoint returns500 while the original host fails DNS. No
independent CFDE-hosted HMP sequence copy was found. Resolver source and HTTP
probes are cached in catalogue/. Do not confuse a CFDE-submitted metadata
package with all referenced sequence files being mirrored by CFDE.

Exact root https://www.hmpdacc.org/ returns200 with unrelated Swedish casino
content in direct GET and web lookup; /hmp/ and /hmp/resources/download/ still
serve HMP archive HTML. Do not treat the root page as a functioning data portal.
The download page documents ascp to aspera.hmpdacc.org with DCC credentials.
/usr/bin/ascp exists, but both aspera.hmpdacc.org and aspera.ihmpdcc.org return
NXDOMAIN from local DNS, Google DNS and Cloudflare DNS. No login or transfer
was attempted; requesting credentials does not resolve this infrastructure block.
Additional old FTP/download hosts public-ftp.ihmpdcc.org and downloads.ihmpdcc.org
fail local DNS. Maryland Genomics documents grc-aspera.igs.umaryland.edu; that
host resolves, but its HTTPS probe timed out and no HMP migration link was found.
Do not substitute an unrelated institutional Aspera host or guess user accounts.

New primary web evidence: IGS/portal_client issue33 reply4131271886 dated
2026-03-26 says the HMP portal is retired and AWS CLI is now the access route.
Issue30 reply2576335639 (2025-01-07) says S3 paths/filenames are not identical to
old HTTPS paths; directory traversal is required. ihmpdcc/drs-server issue1
reply2767465613 (2025-03-31) says the website is no longer maintained and data
migrated to public AWS. A byte-range GET of the exact published Metaphlan2
profile object also returns403 AllAccessDisabled, establishing failure for a
known published key rather than only a guessed assembly path. The bucket
spelling hmpdacc in a2024 comment returns404 NoSuchBucket; hmpdcc is the
repeatedly documented name. A2026 comment about dotfiles describes a different
case where listing worked; it cannot repair AllAccessDisabled at listing.
AWS docs define disabled resource access but do not establish a billing cause.

A2025 third-party Filecoin application claims169TiB of HMP data copied from
s3://hmpdcc, with storage allocations/replicas discussed. No public mapping
from required filenames to content CIDs/download URLs was found. Treat as an
unverified preservation lead, not a verified mirror or recovered assembly.
No email/contact was sent and no Filecoin transfer was attempted. Consolidated
evidence: HMP_web_download_hints_validation_20261109. Preserve current four
ENA alternative assemblies as the verified downloadable leads.
