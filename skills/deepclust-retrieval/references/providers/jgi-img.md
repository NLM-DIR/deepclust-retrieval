# JGI IMG metadata, source contigs, and persistent project cache

Read this reference when mapping DeepClust JGI proteins to nucleotide contigs,
inspecting IMG project files, preparing restoration requests, or reusing project
downloads. The user selected the persistent cache location below.

## Full-contig retrieval

For protein-to-scaffold IDs, set `local_metadata_export` in the IMG batch configuration. The shared `providers/img/img_local_metadata.py` reader uses exact native IDs and taxon context, and caches unambiguous scaffold relationships with known lengths. Keep the online IMG/MER mapper as fallback. Metadata contains no DNA. [Installed Parquet and mapping examples](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/img-local-metadata.md).

The requested workflow retrieves full original nucleotide contigs for TBLASTN.
Keep source files, provider metadata, restoration records, full-contig exports and
contig byte locations. Process the supplied protein IDs. Ask before an unspecified
approach or scope change.

## Persistent locations and scripts

Cache root: `${IMG_CACHE}/`.
Keep project assets here across searches; run-specific hit tables and results can
remain under their search directories on VAST.

Scripts live in `${REPOSITORY}/scripts/deepclust/`:

- `download_img_catalogue.py`: download/reuse public GOLD Excel exports and build
  `catalogue/metadata.sqlite`.
- `img_project_cache.py`: register project aliases; checksum, cache and reuse
  versioned files and resume compatible HTTP GET downloads.
- `audit_img_restoration.py`: GET-only file inventory and restoration audit;
  `--original-only` restricts it to original BLAST subjects. Default batch size
  may be reduced when broad queries are slow.
- `plan_img_downloads.py`: choose required GFF/FNA files or a bundle alternative,
  retain the API's organism/top-hit context, deduplicate file IDs, and write
  `download_plan.json` / `download_plan.tsv` with sizes before transfer.
- `manage_img_restoration.py`: authenticate, register planned archived files,
  persist request IDs, poll readiness, download available files into the project
  cache, and build full-contig indexes. Use `restore --watch`,
  `download --watch`, or the read-only `status` command. See worker logs/status
  files for actual success; authentication, service and bundle-content failures
  must not be counted as completed retrieval.
- `jgi_download_metadata.py`: cache requested projects' public file inventories.
- `prepare_nucleotide_jobs.py`: preserve expanded hit rows and split unique
  proteins into source-specific retrieval tasks.
- `providers/img/retrieve_img_batch.py`: use cached gene/contig indexes, supplied GFF + full
  FASTA, or an explicit mapping. Other source databases have separate
  `retrieve_<source>_contigs.py` scripts.
- `nucleotide_common.py`: shared source classification, `jgi_native()`,
  `jgi_project()`, full-contig extraction, persistence and HTTP caching.
- [Workflow](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/workflow.md): per-source entry points and current limitations.

Inspect the script help/source before assuming a particular option or an
end-to-end authentication/restoration/downloader already exists. These scripts
were added during the November 2026 workflow; authorization and successful API
authentication must still be checked in the current session.

Cache layout:

```text
IMG_cache/
  catalogue/
    goldData.xlsx
    sraBiomeImg.xlsx
    downloads.json
    metadata.sqlite
    catalogue.json
    project_files.sqlite
    restoration_audit.sqlite
    restoration_audit.json
    restoration_audit.tsv
  cache.sqlite
  projects/<canonical-project>/
    metadata.json
    files/<version-prefix>__<original-filename> -> objects/<sha256>
  objects/<sha256>
  partial/<version-key>.partial
  locks/<version-key>.lock
  download_plan.json
  download_plan.tsv
  restoration_queue.sqlite
  restoration_status.json
  download_status.json
  restore_worker.log
  download_worker.log
  http/cache/
  jgi.token                       optional credential; never include in a skill/repo
```

Some catalogue/audit files appear only after their corresponding script runs.
Files with `.partial` or superseded audit names are not completed catalogues.

`cache.sqlite` records projects and aliases; versioned files (JGI file ID,
role, byte count, MD5, SHA-256 and immutable object path); project/file
associations; live inventory snapshots; and full-contig byte locations.  GOLD project IDs and IMG taxon IDs
are aliases of a canonical cached project when their relationship is verified.
Different annotation releases must retain distinct file versions.

A successful cache fetch reuses an existing checksum-verified object without a
new HTTP request. Locks prevent duplicate transfers; a partial HTTP GET is resumed
only if the server honors the requested byte range. Completed files are published
atomically after size/checksum validation. POST-generated JGI download packages
are not automatically resumable by this GET helper: use JGI's supported transfer
method and import completed files into the cache. Never claim all transfer types
support byte-range resume.

## Public metadata available for local use

Official bulk downloads:

- `https://gold.jgi.doe.gov/download?mode=site_excel` -> `goldData.xlsx`.
  Sheets include Study, Biosample, Organism, Sequencing Project, Analysis Project.
- `https://gold.jgi.doe.gov/download?mode=sra_biome_img_excel` ->
  `sraBiomeImg.xlsx`.

These exports are public GOLD metadata, including IMG-linked analysis projects,
not proof of access to every private IMG project or all gene/scaffold annotations.
Preserve source URLs, export/check dates, byte counts and SHA-256 hashes.
Check `catalogue/catalogue.json` for completed import counts rather than reusing
a historical count.

Excel pitfalls verified with these exports:

- Sheet dimensions can incorrectly say `A1:A1`. In openpyxl read-only mode call
  `sheet.reset_dimensions()` before iterating; otherwise only the first cell is read.
- The supplementary SRA/IMG sheet may contain multiple rows for the same GOLD
  analysis project. Do not enforce a unique GOLD-ID primary key on those rows.

Analysis Project fields include `AP GOLD ID`, `AP NAME`, `AP TYPE`,
`AP IMG TAXON ID`, `AP ITS AP ID`, `AP GENBANK` (JSON describing GenBank and
assembly accessions), `AP NCBI SRA IDS`, study/project IDs, gene count and
estimated size. A GOLD/NCBI link may reveal an alternative public assembly;
it does not itself map an individual protein to its scaffold.

Official IMG genome metadata lookup takes numeric IMG taxon IDs, not GOLD
`Ga...` IDs:

`https://img.jgi.doe.gov/cgi-bin/genomesMetadata.cgi?ids=3300027877`

Comma-separated IDs are supported. Resolve GOLD-to-IMG using the local catalogue
or the file metadata first. Passing a GOLD ID directly can produce “No taxon
found” despite the project existing.

## Parse protein/project IDs correctly

DeepClust adds source/biome prefixes. Examples:

- `Environmental_JGI_Aquatic_Ga0209293_100000221` ->
  native gene `Ga0209293_100000221`, project `Ga0209293`.
- `Environmental_JGI_NON_Aquatic_Ga0311366_104406111` ->
  project `Ga0311366`.
- `HostAssociated_JGI_Ga0187909_101576962` -> project `Ga0187909`.

Remove the DeepClust prefix through `_JGI_`, then an optional leading
`Aquatic_` or `NON_Aquatic_`. Do not count `Aquatic` or `NON` as projects.
Use `jgi_native()` and `jgi_project()` rather than recreating a naive underscore
split. Preserve the entire native gene ID: some identifiers encode additional
contig/coordinate fields.

Legacy dataset names may contain underscores (for example
`SL_3KL_010_SEDDRAFT` or `TB_GS09_5DRAFT`) or use identifiers such as
`JGI24140J50213`, `BRPC1`, `ASHM485C`. They require verified metadata mapping
before they can be treated as GOLD project IDs. `loc_<number>` does not identify
a project. Compound historical prefixes also need verification.

Count distinct original subjects separately from expanded cluster members.
Audit all identified projects; explicitly report legacy/unmapped proteins.
The earlier “58 projects” estimate in this conversation was an undercount caused
by prefix parsing and must not be reused. The corrected original-hit input had
103 explicit GOLD IDs, ten legacy prefixes and three `loc_` proteins; verify
current inputs rather than treating these as permanent dataset properties.

## Discover project files through the public API

Verified unauthenticated search:

`https://files.jgi.doe.gov/search/?q=Ga0209293&x=10`

Machine-readable endpoint descriptions:

`https://files.jgi.doe.gov/apidoc/?format=openapi`

Useful fields:

- Top-level `total`, `file_total`, `unique_file_total`, `next_page`,
  `num_tape_files`.
- `organisms[].id` / `agg` / `agg_id`: grouped dataset identifier, e.g.
  `IMG_AP-1165808`.
- `organisms[].top_hit._id`: grouping context used by current restoration payloads;
  do not mistake it for the desired file's ID.
- `organisms[].files[]._id`: the file identifier used for restoration/download.
- Per-file `file_name`, `file_size` (bytes), `md5sum`, `file_status`,
  `file_path`, and `metadata`.
- `metadata.img.analysis_project_id`: GOLD `Ga...` identifier.
- `metadata.img.taxon_oid`: numeric IMG taxon.
- `metadata.analysis_project_id`: internal numeric JGI analysis-project ID,
  sometimes an array. It is different from the GOLD identifier.
- `metadata.img.file_type`: role, including `download_bundle`.

One result group can include files from multiple annotation/GOLD projects.
Select exact GOLD matches, then associate files without an IMG/GOLD label through
the verified internal analysis-project IDs. Do not assign every returned file to
the queried project. Check pagination and per-organism file counts before claiming
a complete inventory. For many projects, quoted OR queries can batch metadata
requests, but broad legacy terms can match unrelated groups; split or refine
queries instead of silently truncating.

The file index supports search by numeric IMG taxon:
`f=img_taxon_oid&q=<taxon>`, as documented in JGI's API tutorial.
This is a useful fallback when the GOLD string does not return an exact match.

## Required files and size estimates

For a protein's full genomic context, obtain:

- The matching assembled gene GFF, usually `<submission>.assembled.gff`.
- The corresponding nucleotide assembly, usually
  `<submission>.assembled.fna` or `final.contigs.fasta`.
- `<submission>.assembled.names_map` if the GFF/assembly scaffold names differ.

Use native gene IDs to obtain the GFF seqid, then return that complete FASTA
record. Preserve source IDs, mapping evidence, sequence length and checksums.
Never substitute a CDS slice or back-translated protein for a full contig.
An IMG download bundle may be a smaller compressed alternative; verify its
manifest/README or contents include the needed GFF and nucleotide assembly.

Before transfer, produce a plan containing project, file ID, role, filename,
availability state, expected bytes, MD5 and selected download strategy.
Sum unique file IDs/checksums, not repeated proteins or project aliases.
Distinguish compressed bundle transfer bytes from uncompressed individual files.
Use explicit GB (10^9 bytes) versus GiB (2^30 bytes).

Observed example for `Ga0209293`, mapped to IMG `3300027877`:

| File | JGI _id | Bytes |
|---|---|---:|
| `187690.assembled.gff` | `5af827f864d0b33747751452` | 656967438 |
| `187690.assembled.fna` | `5af827f664d0b3374775144c` | 1468961965 |
| `187690.assembled.names_map` | `5af827f864d0b33747751451` | 112982694 |
| `3300027877.tar.gz` | `5af827f564d0b33747751448` | 1040239889 |

These are examples from the checked release, not immutable current status.
Re-query availability before action. The two individual GFF/FNA files total
2,125,929,403 bytes; the bundle is a separate alternative, not an extra required
download. Saved raw examples/file inventory are under the original search's
`nucleotides/jgi_metadata_probe/` directory.

## Restoration, authentication and tracking

States:

- `RESTORED`: currently on disk and downloadable.
- `PURGED`: disk copy removed; archived tape copy remains.
- `RESTORE_REGISTERED`: restoration registered but not yet ready.

Report exact per-file states. `num_tape_files` can include files with restoration
registered, so it is not necessarily the number literally marked `PURGED`.
A registered state does not establish who submitted the request, the request ID,
or an ETA. The GFF and FNA are separate files and may become ready separately.
Restoration is file-level; requesting one contig normally still requires its
archived assembly file, unless an independent public mirror serves that contig.

Public search metadata was accessible without authentication. Restoration and
data download require JGI authentication. Direct the user to
`https://data.jgi.doe.gov/`, sign in, avatar menu -> **Copy My Session Token**.
The agreed credential file is
`${IMG_CACHE}/jgi.token`, mode 600.
Read it directly into the request header without printing it, exposing it in
process arguments, or storing it in repository/skill files. Copy the token into
the `Authorization` header. The checked OpenAPI schema requires
`Bearer <token>`: preserve an existing Bearer prefix, or prepend it once to a raw
token. Verify the current schema if authentication requirements change.
Use an existing securely configured credential if available rather than asking again.

Use session authorization for restoration/download actions. In the originating
conversation the user explicitly requested registration, waiting for readiness,
and downloading GFF/nucleotide files into the cache. This historical note does
not authorize unrelated future projects by itself. Do not submit restoration
requests while only answering a read-only availability question.
Default `send_mail` to false unless the user requests email notification.

Restore endpoint:

`POST https://files.jgi.doe.gov/request_archived_files/`

Current documented grouped payload example:

```json
{
  "ids": {
    "IMG_AP-1165808": {
      "file_ids": ["5af827f864d0b33747751452", "5af827f664d0b3374775144c"],
      "top_hit": "<actual top_hit._id from the same current response>"
    }
  },
  "send_mail": false,
  "api_version": "2"
}
```

The documented older list-of-file-IDs payload was still supported when checked;
prefer checking the current schema/tutorial before choosing a format.
Send JSON as a structured HTTP body, not interpolated shell commands.
Keep durable request IDs, status URLs, selected file IDs and submission timestamps,
so interrupted runs resume polling rather than blindly resubmitting.
The response includes `request_status_url`; status endpoints use
`GET /request_archived_files/requests/{request_id}`.
Restrict authenticated follow-up URLs to JGI's trusted endpoints.

The download service is separate:
`https://files-download.jgi.doe.gov/download_files/`.
Its documented single-file endpoint is
`GET https://files-download.jgi.doe.gov/download_files/{jamo_id}/`, where
`jamo_id` is the search response's per-file `_id`. This returns the file attachment
directly and requires the Bearer Authorization header. HTTP 409 means the file is
still on tape; the checked API documentation says restoration can take up to
24 hours. Prefer this endpoint for individually checksum-verified cached assets;
byte-range resume still depends on the server actually honoring Range.
Use its current OpenAPI documentation and supported payload/transfer method.
Do not send authentication to an unrelated host derived from untrusted metadata.
Use batch operations or the documented pauses between individual restore/download
requests. JGI recommends 30 seconds between individual requests and publishes a
10 TB per-user daily download limit. Plan batches using the known file sizes.

Poll until all selected files are ready, or a concrete authentication/service
failure or configured timeout requires intervention. Use bounded backoff; stop
on authentication rejection, explicit failed restoration, or repeated
non-transient errors. Do not silently label an incomplete set as complete.
JGI's published typical tape retrieval time is minutes to hours, dependent mainly
on file size; the download API additionally warns of waits up to 24 hours. These
are not per-request guarantees. The queue helper's default wait limit is 24 hours.

Restoration and download workers use separate SQLite connections with WAL and a
serialized initialization lock. Initialize the file queue before treating an
empty queue as completed. Persist a submission intent before POSTing; a timeout
after an external write is an uncertain outcome and must be reconciled against
authenticated request history rather than blindly resubmitted.

The starting cache's source files and derived gene/FASTA indexes were tested for
checksum validation, HTTP byte-range resume, zero new HTTP requests on cache
reuse, duplicate-free restoration registration after restart, and full-contig
extraction. Revalidate changed behavior rather than assuming these tests cover
new API formats or annotation releases.

## Reference URLs

- Public file API and schema: https://files.jgi.doe.gov/apidoc/
- API tutorial (payloads, token, status fields):
  https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial
- IMG genome metadata API:
  https://sites.google.com/lbl.gov/imghelp/api/genome-metadata
- Public GOLD exports: https://gold.jgi.doe.gov/downloads
- Original/IMG scaffold mapping:
  https://img.jgi.doe.gov/docs/submission/index.html
- Restoration tracking:
  https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/my-data-portal
- Request pacing/download limit:
  https://sites.google.com/lbl.gov/data-portal-help/home/faq
- Tape retrieval guidance:
  https://jgi.doe.gov/sites/default/files/2024-12/DataTools_DataManagementPolicy.pdf



## IMG/VR bulk metadata: grouped POST fallback (verified 2026-11-06)

IMG/VR has a separate JGI dataset, `Custom_MPI-IMG_VR`; searching `q=IMG_VR`
alone did not find its files. Retrieve the public inventory with:

`https://files.jgi.doe.gov/search/?datasets=Custom_MPI-IMG_VR&api_version=2&x=50`

The page size limit is 50. Select releases using each file's
`metadata.portal.display_location`, not the legacy homepage's date labels.
The corrected all-sequence IMG/VR v4.1 release is `IMG_VR_2022-12-19_7`.
Its metadata files are:

| File | JAMO `_id` | Bytes |
| --- | --- | ---: |
| README.txt | 63a22c0c3b5d0133c73fb09b | 4332 |
| IMGVR_all_Sequence_information.tsv | 63a22c0c3b5d0133c73fb097 | 5047197637 |
| IMGVR_all_Host_information.tsv | 63a22c0c3b5d0133c73fb099 | 696380987 |

The single-file GET returned HTTP 404 for README and sequence metadata despite
valid authentication. The documented grouped **POST** to
`https://files-download.jgi.doe.gov/download_files/` successfully returned a ZIP
containing README and host metadata. Use this structured body, with the current
inventory's `top_hit._id` and selected file ID:

```json
{"ids":{"Custom_MPI-IMG_VR":{"file_ids":["63a22c0c3b5d0133c73fb09b"],"top_hit":"5a68dc247ded5e2d714109d7"}},"api_version":"2","send_mail":false}
```

Read the Bearer token from the established secret file; do not put it in command
arguments. A 404 from single-file GET does not prove the data are unavailable.
Try the documented grouped POST before treating such files as blocked.

Reusable helper: `scripts/deepclust/providers/imgvr/img_vr_cache.py`.
Run `python3 .../img_vr_cache.py --watch` under nohup. Its persistent cache is
`${IMG_VR_CACHE}/`; it pins the inventory selection in
`metadata_download_plan.json`, reports `status.json`, and publishes
`metadata_ready.json` only after all three files pass size and MD5 checks.
Verified content uses `objects/<sha256>` and `cache.sqlite`, with release links
under `projects/<release>/files/`. ZIP paths are never extracted directly.
The helper reuses verified completed objects/ZIPs on restart. A partially received
POST ZIP must be restarted; it does not claim HTTP byte-range resume for POST.
With `--watch`, authentication/network failures wait and reload the token every
60 seconds. Other persistent HTTP errors stop for investigation.

The source README defines `Taxon_oid`, `Scaffold_oid`, and coordinates of each
UViG on its original scaffold. `whole` denotes a complete scaffold; a provirus
record is a region of the original host scaffold. Full host-scaffold retrieval
therefore needs the source project's nucleotide FASTA, not just IMG/VR's viral
FASTA. Giant-virus MAGs may span multiple scaffolds. Do not label metadata-only
preparation as a complete protein-to-contig resolver.

The IMG project restoration/download workers now reload `jgi.token` during
polling/downloads. In watch mode an expired token leaves queued files pending
and waits for replacement. This is automatic credential reload, not automatic
token issuance or refresh; an access token alone cannot supply a refresh token.

IMG/VR outcome in the dated example: all three metadata files passed size/MD5 verification; `metadata_ready.json` is published. The grouped POST route resolved the single-file GET 404 blocker. See the separate `deepclust-img-vr/references/memo.md` for the exact observed table headers and remaining resolver work.


Full catalogue scan/comparison completed2026-11-06/07. Reuse the completed whole-database IMG catalogue comparison; it accounts for every row of the full19.39billion-row DeepClust table. Current IMG public catalogue249,898datasets;19,209directly identified DeepClust Ga projects. See deepclust-img/references/memo.md for UI filter/export pitfalls, unresolved identifiers and validated difference lists. Do not redo this full scan for a BLAST-hit status report.
