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
