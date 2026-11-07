# IMG/VR: procedure and investigation memo

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

Metadata downloader implemented; protein membership and nucleotide retrieval are not yet a complete resolver.

## Local implementation and cache

Cache: `/netmnt/vast01/cbb01/tolstoy/IMG_VR_cache`.

Scripts:
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/img_vr_cache.py`

Legacy run source key: `img_vr`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

1. GET the public inventory using `datasets=Custom_MPI-IMG_VR`, `api_version=2`, `x=50` (50 is the maximum page size).
2. Pin `metadata.portal.display_location=IMG_VR_2022-12-19_7`, the corrected all-sequence v4.1 release. The legacy homepage uses a different date label; trust the actual inventory release folder.
3. Use grouped POST `/download_files/` with the file ID, organism ID `Custom_MPI-IMG_VR`, current `top_hit._id`, `api_version=2`, `send_mail=false`, and the shared Bearer credential.
4. Read the returned ZIP, validate each selected member against original file size and MD5, and publish checksum-addressed objects. ZIP member paths must not be extracted directly.

```bash
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/img_vr_cache.py --watch
```

Run long transfers under nohup. Monitor `status.json`, `metadata_download.log`, and `metadata_ready.json`. The helper handles metadata only; do not claim that downloading these tables also installs a protein-to-nucleotide resolver.

## Verified investigation, failures and limits

Investigation 2026-11-06: the valid token fetched a known IMG source file with HTTP 200. Single-file GET for IMG/VR README and sequence metadata returned HTTP 404. The documented grouped POST successfully retrieved README and host metadata; both passed published MD5/size checks. Sequence metadata then downloaded and entered verification. Thus a single-file GET 404 was not evidence that these files were absent.

Selected file IDs: README `63a22c0c3b5d0133c73fb09b` (4332 B); sequence information `63a22c0c3b5d0133c73fb097` (5047197637 B); host information `63a22c0c3b5d0133c73fb099` (696380987 B). Total 5743582956 B. Inventory also lists protein FASTA `63a22c0c3b5d0133c73fb095` (31477831962 B) and nucleotide FASTA `63a22c0c3b5d0133c73fb093` (48319030883 B). Those large FASTAs were not acquired by the metadata helper.

`metadata_download_plan.json` pins selection, `cache.sqlite` indexes immutable `objects/<sha256>`, and `projects/<release>/files/` links them. Completed objects and ZIPs survive restart. An incomplete streamed POST ZIP restarts; HTTP byte-range resume for POST is not implemented. Watch mode reloads the token and retries authentication/network failures every 60 seconds. A plan change requires a separate cache/selection.

README provides `Taxon_oid`, `Scaffold_oid`, and coordinates. `whole` means entire scaffold. Provirus entries contain only the viral region; full host scaffolds require the original IMG project FNA and exact scaffold mapping. Giant-virus MAGs may include multiple scaffolds. Protein-header membership and original scaffold identifiers still require verification before claiming general retrieval.

Tests reject wrong checksums, ambiguous ZIP members, and unsafe extraction paths; verified members retain published source provenance.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Historical combined investigation: `/home/tolstoy/LOGAN.dir/scripts/deepclust/NUCLEOTIDE_RETRIEVAL.md`.
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://files.jgi.doe.gov/search/?datasets=Custom_MPI-IMG_VR&api_version=2&x=50
- https://files-download.jgi.doe.gov/download_files/
- https://genome.jgi.doe.gov/portal/IMG_VR/IMG_VR.home.html
- https://img.jgi.doe.gov/docs/IMG-VR.pdf

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


## Completion receipt: 2026-11-06 10:10 EST

All three selected metadata files finished downloading and passed published
size/MD5 validation. `metadata_ready.json` and `status.json` (`metadata_ready`)
confirm the completed metadata cache. This resolves the earlier single-file GET
404 blocker through the grouped POST route; it does not complete protein mapping
or download the separate nucleotide/protein FASTAs.

Observed metadata column headers (read directly from verified cached objects):

IMGVR_all_Host_information.tsv:

`UVIG`, `Prediction method`, `Host taxonomy prediction`

IMGVR_all_Sequence_information.tsv:

`UVIG`, `Taxon_oid`, `Scaffold_oid`, `Coordinates ('whole' if the UViG is the entire contig)`, `Ecosystem classification`, `vOTU`, `Length`, `Topology`, `geNomad score`, `Confidence`, `Estimated completeness`, `Estimated contamination`, `MIUViG quality`, `Gene content (total genes;cds;tRNA;geNomad marker)`, `Taxonomic classification`, `Taxonomic classification method`, `Host taxonomy prediction`, `Host prediction method`, `Sequence origin (doi)`


## Hit-input audit: 2026-11-06

The user requested nucleotide retrieval for IMG/VR hit proteins. Inspected
`diamond.full_clusters.tsv` under the XPO98011_shards_20261105_201248 run:
174543 rows, 174305 unique member proteins, 670 original subjects.
No sseqid/member_id matched an explicit IMGVR_, IMG_VR_ or UViG_ family.
The 2283 GPD_proteome_uvig_ member IDs belong to GPD, whose worker task state
already reports downloaded. Do not classify generic `uvig` substrings as IMG/VR.
An IMG protein may occur in an IMG/VR genome, but that requires an official
identifier crosswalk; absence of an IMG/VR prefix is not proof of no overlap.
Requested the intended hit file or a representative protein accession before
choosing the mapping route or downloading the separate 80 GB release FASTAs.
Audit receipt: `/netmnt/vast01/cbb01/tolstoy/IMG_VR_cache/current_hits_audit.json`.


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
