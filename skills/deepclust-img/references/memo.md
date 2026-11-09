# JGI IMG: procedure and investigation memo

Recorded: 2026-11-06. Dated observations require a live refresh before a status report.

## Capability

Implemented shared project cache and cache-only batch retrieval; cache misses depend on restoration and authentication.

## Local implementation and cache

Cache: `/netmnt/vast01/gp/home/tolstoy/IMG_cache`.

Scripts:
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/img_cached_contigs.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/img_project_cache.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/manage_img_restoration.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/audit_img_restoration.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/download_img_catalogue.py`
- `/home/tolstoy/LOGAN.dir/scripts/deepclust/jgi_download_metadata.py`

Legacy run source key: `jgi`. The IMG/VR metadata helper is independent of the
legacy source classifier; do not assume IMG/VR IDs are automatically routed by it.

## Reusable procedure

1. Parse DeepClust provenance prefixes using `jgi_native` and `jgi_project`; do not guess contigs by trimming the last gene suffix.
2. Resolve GOLD/project/taxon aliases against the cached catalogue. Bare numeric IMG gene IDs need an explicit project.
3. Query cached exact gene/scaffold mappings first. For misses, use selected-scaffold retrieval or Workspace batch/export ingestion (IMG_SCAFFOLDS.md).
4. Only for a later explicit user request for whole-project data: inventory and size exact source files, register restoration once, verify downloads and index them. Whole-project acquisition is disabled by default.
5. Export complete contigs using read-only indexed lookup. Multiple immutable nucleotide versions are explicit; use `--nucleotide-version` to pin a version.

```bash
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/img_cached_contigs.py --accessions proteins.txt --output new_img_output
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/img_cached_contigs.py --blast hits.tsv --protein-column sseqid --output new_img_output
```

For standard headerless outfmt 6 add `--headerless`; for expanded clusters choose `--protein-column member_id`. Use `--project` or `--project-column` for bare gene IDs. `--resume` re-exports the identical request after the shared cache grows.

## Verified investigation, failures and limits

`cache.sqlite` contains projects, aliases, files, project_files, genes, sequences, indexes and inventories. `objects/<sha256>` stores immutable content; project files link to it. GFF gene aliases join exact scaffold headers to byte-indexed full FNA records. Catalogue data live under `catalogue/metadata.sqlite` and `catalogue/project_files.sqlite`. Never run a full COUNT over the approximately 48 GB gene index for a routine status query; use queue counts and indexed point lookups.

`restoration_queue.sqlite`, `restoration_status.json`, `download_status.json`, worker logs and `restoration_workers.launch.json` preserve progress. The download JSON can be stale while no files become ready: inspect the queue and live processes. At 2026-11-06 10:03 EST, 81 files were cached, 102 awaited restoration, six requests remained registered, and no queue errors existed. This is a dated snapshot, not a current count.

The token file is `jgi.token`, mode 600. Never copy its contents into skills, memos, commands, or logs. In watch mode workers reload the file during polling/downloads and retain pending files after HTTP 401/403. Credential reload does not issue a new token. Cached retrieval needs no authentication. Do not blindly repeat a restoration POST after an uncertain submission; reconcile request history.

Verified fixture behavior: complete contig rather than CDS, all BLAST columns and duplicate rows retained, read-only DB access, explicit version selection. A renewal simulation verified HTTP 401 -> token replacement -> successful download without losing queue state. See the parent skill's `references/jgi-img.md` for exact API payloads and policies.

## Evidence and future updates

Inspect script implementations, cache receipts and live status files to confirm behavior.
Historical combined investigation: `/home/tolstoy/LOGAN.dir/scripts/deepclust/NUCLEOTIDE_RETRIEVAL.md`.
Shared user constraints and input/output conventions: [batch protocol](../../deepclust-retrieval/references/batch-protocol.md).

Provider URLs:

- https://files.jgi.doe.gov/apidoc/
- https://files-download.jgi.doe.gov/apidoc/
- https://gold.jgi.doe.gov/downloads

On future work append the date, exact source/release, attempted command or API route (without secrets), observed result, validation and remaining action. A script name alone is not evidence of full provider support.


Request702760 rechecked 2026-11-06: all20 files are already cached,23231280096bytes (21.64GiB), no queue errors. The historical main jgi/state.sqlite still had zero extracted hits after29 projects were indexed; a fresh cache-only batch export was launched to jgi/shared_cache_extract_20261106. Consult its summary.json or shared_cache_extract.log for the actual protein/contig count; do not confuse cached projects with extracted hits.

Fresh extraction checkpoint at2026-11-06 10:43 EST:351 unique IMG hit proteins matched345 complete cached contigs after12781 input rows. Export was still running across109599 unique IMG proteins. In parallel, Metaclust had38 proteins resolved to38 full original JGI scaffolds. These are separate source hit sets; do not confuse either with the number of cached files or bundles.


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
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`/home/tolstoy/LOGAN.dir/scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; LOGAN presence needs --catalogue; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.


## Targeted IMG/M exports: official alternative to complete bundles (2026-11-06)

Correction: complete project bundles are a limitation of our implemented file-cache
acquisition path, not a universal IMG/M restriction. The documented IMG interface
supports identifier-based selection and export of full scaffold nucleotide FASTA.

Verified official workflow:
1. Import exact native gene IDs into a Workspace Gene Set, retaining the correct
   IMG taxon and assembled/unassembled namespace. Workspace header is
   `gene[TAB]set_name`; metagenome records are
   `[IMG taxon ID] assembled [native gene ID]`. Gene Cart instead uses `gene_oid`
   as its header. Bare isolate gene IDs are numeric.
2. Select the Gene Set; Genomes & Scaffolds -> View Scaffolds, or Save Scaffolds
   of Selected Gene Sets. This is the documented server-side gene-to-scaffold
   relationship lookup; local GFF is not required for this interface workflow.
3. Save the selected scaffold set or put it in Scaffold Cart. Scaffold Cart ->
   Upload & Export & Save -> Fasta Nucleic Acid File. For large exports submit a
   computation job. Workspace Scaffold Set -> Import & Export also provides FASTA,
   Excel and GFF export. This is scaffold nucleotide export, not merely gene CDS.
4. Cache validated downloaded records and identifier mappings with taxon/native
   IDs, release, source URL, full length and checksum. Do not infer gene-to-contig
   identity by truncating a gene suffix, or substitute a newer assembly silently.

Documentation:
- https://sites.google.com/lbl.gov/imghelp/home/download explicitly distinguishes
  Genome Cart downloads (a JGI Data Portal API wrapper) from Gene/Scaffold Cart
  sequence exports. Genome Cart alone will not avoid file restoration.
- https://img.jgi.doe.gov/docs/IMGWorkspaceUserGuide.pdf section 5.2 documents
  selected genes -> scaffolds; section 5.1.1 and 6.1.1 document selected GFF exports.
- https://img.jgi.doe.gov/docs/Saving%20Sharing%20and%20Analyzing%20User%20Defined%20Bins.pdf
  page 4 explicitly documents full scaffold nucleic-acid FASTA and background export.
- https://img.jgi.doe.gov/docs/faq/ documents cart/Workspace import formats.
- https://img.jgi.doe.gov/docs/ScafCart.pdf is a dated 2020 guide mentioning a
  20,000-scaffold Cart limit. Prefer Workspace/batches for large collections;
  do not treat the historical number as a verified current service limit.

Actual access tests, not an end-to-end export success:
- GET /cgi-bin/mer/main.cgi?section=GenomeCart&page=genomeCart returned HTTP 200
  but actual body is the IMG/MER JGI SSO/ORCID login landing page, both anonymous
  and with the existing valid Data Portal Bearer token. HTTP 200 is not proof
  of authenticated IMG/MER access. Public IMG/M is linked as /m; expert as /mer.
- GET /cgi-bin/m/main.cgi?section=GeneDetail&page=geneDetail&gene_oid=646314661
  returned HTTP 403 browser challenge, both anonymous and with Bearer token.
  Do not bypass the challenge or log credentials. Data Portal tokens do not
  establish a browser session in these tests.
- No full scaffold was retrieved through this targeted route during these probes.
  A supported unattended API equivalent has not been established. Official GUI
  capability is confirmed; automated export and availability of historical genes
  remain to be validated using a legitimate authenticated IMG session.
- Evidence: IMG_cache/targeted_export_investigation_20261106 contains downloaded
  official PDFs, web_access_probes.json and probe HTML. Credentials are not saved.

Coverage context, distinct from interface capability:
109,599 requested unique IMG proteins yielded 2,379 found proteins / 2,285 full
contigs through the current cache. 86,328 proteins refer to 6,306 inferred labels
absent from project aliases; those labels are not all validated distinct projects.
18,335 proteins refer to 74 known but unindexed projects: 36 projects / 13,660
proteins have nucleotide files but no GFF; 38 / 4,675 have neither. None have both
files already available but simply unindexed. Another 2,557 lack a project prefix.
The restoration audit targeted only 113 original-BLAST project labels using
--original-only, whereas this export includes expanded cluster members. Therefore
its queue does not cover all expanded-input cache misses. GOLD metadata can help
resolve Ga analysis IDs to IMG taxa, but release/alias conflicts require validation.
PURGED inventory status means removed from disk with a tape copy, not permanent
loss. Preserve ongoing registered restoration requests while testing targeted export.


## Implemented selected full-scaffold workflow (2026-11-06)

New entrypoint: `scripts/deepclust/img_scaffold_retrieval.py`. Read
`scripts/deepclust/IMG_SCAFFOLDS.md` for the complete CLI/export contract.
Required job parameters: --mode, --accessions/--blast, --cache, --output, --release.
BLAST input supports --protein-column, --headerless and --fields. Every BLAST
column/AA sequence, duplicate input row and one-to-many mapping is retained.

Modes:
- prepare --offline: resolve exact IMG taxa from explicit --taxon-id/--taxon-column,
  --taxon-map or a supplied --catalogue GOLD SQLite export plus existing aliases;
  write official Workspace gene-set import batches. Alias conflicts are reported,
  not resolved by selecting a newer assembly. Numeric IMG gene IDs need no project.
- retrieve: reuse selected-scaffold and existing complete project caches first;
  follow documented Gene Detail queries, actual gene-table scaffold links, and
  explicit full DNA export links/forms. The HTML adapter verifies gene identity,
  scaffold identity, official full length and DNA alphabet. It rejects CDS windows,
  login pages and unsupported layouts; no unverified endpoint is guessed.
- ingest: accept official Workspace full-scaffold FASTA plus normalized official
  mapping TSV (taxon_oid,gene_id,scaffold_id,length), or GFF with --taxon-id and
  explicit full-scaffold extents. Maximum CDS coordinate is not a full-length
  substitute. --source-url and export hashes preserve mapping provenance.

Optional --cookie-file is an existing legitimate IMG browser session in private
Netscape format (chmod600), never a Data Portal Bearer token. Cookies and hidden
form fields are never persisted in receipts. Requests are same-origin only, with
configured timeouts/throttling and explicit auth/network/service failures. The
batch stops further remote attempts on those failures. Use --resume after session
renewal or export ingestion; input/release/lookup identity must remain unchanged.

Selected cache, under the explicit shared IMG cache root:
- scaffolds/cache.sqlite: release/taxon/gene/scaffold mappings, lengths, hashes,
  aliases and per-mapping evidence;
- scaffolds/objects/<sha256>: immutable full-scaffold FASTA;
- scaffolds/locks/: gene fetch/recheck and publication locks.
The existing 48GB project gene cache and restoration queues are unchanged. The new
entrypoint reads both cache types; older img_cached_contigs.py reads only the
assembly/GFF project index, so use the new entrypoint for targeted exports.
Generic controls and gene-detail endpoints are in runtime_defaults.json and
source_releases.json, with explicit --defaults-file/--sources-file overrides.

Verification: 14 new tests pass, covering mocked HTTP gene->scaffold->POST DNA
export, offline reuse, numeric genes, duplicate/AA preservation, all one-to-many
links, full-length/CDS checks, GFF imports, alias conflicts, authentication and
corrupt/conflicting cache objects. The 3 existing project-cache tests and 4
configuration tests also pass (21 focused tests total).

Live two-protein smoke test:
- Environmental_JGI_NON_Aquatic_Ga0079226_101964201 reused one existing full contig.
- HostAssociated_JGI_Ga0123349_1000082010 resolved its taxon via GOLD but the live
  gene-detail request returned browser_auth_required. One official Workspace batch
  was generated. No newly downloaded live targeted scaffold has been validated.
- Output: current run nucleotide_by_db/jgi/scaffold_retrieval_20261106/live_smoke.
  All input BLAST columns and member_sequence were retained.

Full-current-hit Workspace preparation was started offline under nohup with a
recorded argv/PID in scaffold_retrieval_20261106/prepare_resume.launch.json. It uses
small indexed-project membership tables before probing the large gene cache and
one consistent GOLD metadata read snapshot. Consult batch_prepare/status.json and
the worker/log; do not report the old partial status as a completed preparation.
A usable authenticated IMG session and real layout verification remain necessary
for live automatic downloads. The cache importer and identifier-batch preparation
are usable independently of that remaining access requirement.


Full Workspace batch preparation completed at 2026-11-06 18:33:47 EST:
109,599 unique proteins / 109,721 BLAST rows; 2,379 proteins already found in cache
(2,285 complete contigs); 99,247 uncached genes ready in 100 official Workspace
import batches; 7,973 remain taxon_required. These are prepared identifiers, not
99,247 newly downloaded sequences. No new HTTP scaffolds were downloaded.
Output: nucleotide_by_db/jgi/scaffold_retrieval_20261106/batch_prepare in the
XPO98011_shards_20261105_201248 run. validation.json confirms all 109,721 rows,
all15 original columns and member_sequence preserved, with all100 batch hashes and
99,247 distinct gene import records checked. The optimized complete run took
approximately106 seconds (worker startup plus metadata/cache reads and exports).
The first slow preparation attempt was stopped and resumed with indexed-project
membership gating; no restoration/download workers were interrupted.


## Chrome authenticated-session transfer (2026-11-06)

The user signs in to IMG/MER on Chrome for macOS. In DevTools -> Network, reload
an already authenticated IMG page, select its main.cgi document request, and use
Copy -> Copy as cURL (bash if offered). Save the clipboard with pbpaste to a
private file (umask077); do not execute the copied command or paste it into chat.
Transfer via the established tolstoy@ncbi gateway to
/netmnt/vast01/gp/home/tolstoy/IMG_cache/credentials/img_chrome_request.txt
on cbbdev12.be-md.ncbi.nlm.nih.gov. The credentials directory is mode700.

New helper scripts/deepclust/img_chrome_session.py parses only text using shlex;
no curl command, shell expansion, network request or copied payload is executed.
It accepts Cookie headers and Chrome's -b/--cookie and --url forms, verifies the
explicit HTTPS origin and main.cgi document, and saves host-only session cookies
restricted to that CGI directory. Output is Netscape format, atomically published
mode600. No cookies/headers/URL query values are printed. Private input permissions
are required. Import command, once the user uploads the actual file:

python3 scripts/deepclust/img_chrome_session.py \
  --input /netmnt/vast01/gp/home/tolstoy/IMG_cache/credentials/img_chrome_request.txt \
  --output /netmnt/vast01/gp/home/tolstoy/IMG_cache/credentials/img_browser.cookies \
  --origin https://img.jgi.doe.gov

Use --replace explicitly when renewing an existing cookie file. Select a page
already displaying IMG data, not an auth.jgi/ORCID login callback. Test the resulting
--cookie-file against the matching /cgi-bin/mer/main.cgi base URL, since the
converter conservatively scopes the cookies to the copied CGI directory.
Actual remote cookie expiry is unknown to a copied Cookie header; server-side
expiry still applies. Never infer successful authentication from cookie conversion.
Validate with one uncached gene and the real authenticated HTML/export layout.
After validated conversion/use, remove the owned raw copied-request file to avoid
retaining unrelated request headers. Do not delete the protected session jar while
an active job needs it. Do not attempt to bypass a remaining browser challenge.
Four new converter tests plus four configuration tests passed. Chrome official
reference: https://developer.chrome.com/docs/devtools/network/reference/ .


## User policy: selected scaffolds only (2026-11-06, 18:43 EST)

User explicitly rejected downloading a whole genome/project bundle for a gene hit
because of disk waste. IMG/M acquisition now defaults to scaffold_only. Retrieve
only the complete source scaffold(s) needed by the hit, store their official ID
mapping and cache them for later hits. If authentication/mapping prevents this,
report the reason and wait for that issue to be resolved; do not automatically
fall back to a complete bundle or project-wide nucleotide FASTA/GFF acquisition.
Whole-project acquisition requires a later explicit user request for that scope.
Existing cached project files remain usable without additional network transfer.

Stopped and verified exited: IMG download worker3866474, IMG restoration
worker3893977, Metaclust JGI restoration worker3893978 and Metaclust JGI
whole-assembly retrieval worker3880146. Durable queue records/request IDs remain;
this does not assert cancellation of requests already submitted to JGI. No
completed source files were deleted. IMG/M acquisition_policy.json records this
switch; download/restoration statuses and Metaclust jgi_status.json now explicitly
say stopped_scaffold_only rather than implying active downloads.

manage_img_restoration.py and metaclust_jgi.py reject whole-project acquisition by
default before opening queues/reading credentials/submitting requests. Their
explicit --acquisition-mode whole_project option is reserved for later user-
requested whole-project work. Runtime defaults are external. ProjectCache.fetch
also blocks new remote JGI whole-project bundle/nucleotide/GFF downloads by
default while permitting verified cache reuse and local imports. Its host policy
is in source_releases.json; non-JGI sources are unaffected. The selected scaffold
HTTP/export importer remains available. Three policy tests, fourteen scaffold
regressions, four configuration tests and six Metaclust regressions passed.


## Full assemblies/bundles deleted at user's request (2026-11-06)

The user explicitly clarified that full assembly bundles should be deleted. The
cleanup is complete, not merely a stopped download. Exact manifest:
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/cleanup_full_assemblies_20261106/manifest.json`;
validation.json beside it records post-deletion checks.

Removed 310,150,485,444 bytes (310.15GB, approximately289GiB): all13 full
bundle objects,127 complete assembly FASTA objects,32 full-project GFF objects,
59 corresponding whole-FASTA sidecar indexes (231 object files total), and the
superseded approximately51.35GB gene/index SQLite file plus12.37GB WAL and SHM.
No bulk database backup was retained. All paths were scoped to this shared IMG
cache; unrelated source caches, project metadata, credentials, and selected-hit
output files were preserved.

Before deletion, validated selected IMG and Metaclust hit contigs were repacked
into immutable selected-scaffold subsets, preserving exact native scaffold/gene
IDs, full lengths, checksums, original source file/version provenance in the
manifest, and official gene-to-scaffold relationships. The replacement cache has
2,487 selected full scaffolds / 2,585 gene links, including
206 recovered Metaclust JGI proteins. Retained nucleotide content is
7,477,402 bytes (7.48MB); cache.sqlite is now
22,339,584 bytes (22.34MB). All278 project metadata records/aliases
and inventory/file receipts remain. Historical full files are explicitly marked
`deleted_by_user`, not `complete`; active file roles are `selected_nucleotide`.
The entire IMG cache is approximately1.9GiB, mostly project catalogue metadata.

Existing ProjectCache.retrieve_gene and img_cached_contigs.py still work for the
retained exact genes. Each subset has a new immutable version key and a
selected_scaffold_subset source file identifier; retained_versions in the manifest
maps these back to their original full-source versions. Original --nucleotide-version
pins reference deleted whole files and must not be described as still cached.
Indexes marked complete describe these selected subsets, not whole projects.
Other genes in the same project remain cache misses, not proof of source absence.

Cleanup tool: scripts/deepclust/prune_img_assemblies.py with explicit --cache,
--mapping (prior validated IMG extraction), --fasta, optional --metaclust-state,
--output and --apply. It validates all selected records and cache lookup before
unlinking registered whole-project objects/sidecars and replacing the bulky index.
A live run was saved in cleanup_full_assemblies_20261106.launch.json under nohup.
Two destructive-cleanup fixture tests and four configuration tests passed.
Policy remains scaffold_only; no automatic restoration or redownload is allowed.


## Authenticated scaffold probe completed 2026-11-06 20:04 EST

The Chrome cookie session works with the IMG/M /cgi-bin/mer/main.cgi interface.
The normal GeneDetail Scaffold Source link provides the official scaffold ID and
full length; Scaffold Cart upload and export_type=fna-scaffold retrieve the full
contig. Do not use the gene DNA/CDS window. Two earlier live scaffold tests passed.

The sequential_probe_20261106 trial completed all ten requested proteins in
359.858 seconds: eight proteins yielded eight validated full contigs, one had a
network_error, and one had scaffold_not_in_cart. Both unresolved proteins belong
to Ga0172381; these errors do not establish that the source contigs are absent.
Successful requests took 26.891–46.989 seconds. The probe has exited normally.
Results are under the current XPO98011 run's nucleotide_by_db/jgi/
scaffold_retrieval_20261106/sequential_probe_20261106/status.json.

The earlier bulk Gene Cart uploads stalled with 250 and 50 genes and remain
stopped at the user's request. No production bulk batch finished. The displayed
25,000-gene banner is a capacity limit, not evidence that the cart is full.
Sequential retrieval is validated but too slow for approximately 99,000 pending
genes. Official Data Portal API and metadata-only GFF acquisition are under
investigation; no global downloadable gene-to-scaffold mapping has been verified.
No full assembly/bundle download was restarted.


## Short command for a known scaffold (2026-11-06)

scripts/deepclust/img_download_scaffold.py now accepts --config CONFIG followed
by TAXON SCAFFOLD OUTPUT. Configuration explicitly supplies cookie_file, base_url,
sources_file and defaults_file; no experiment/path/credential defaults are embedded.
The workspace has img-download.json and an img-scaffold symlink, permitting:
./img-scaffold --config img-download.json 3300012983 Ga0123349_10000820 output.fna
The native cart helper validates exact identity and full length and removes only
newly added cart selections. Output is published without overwriting existing data.
This direct export command writes the specified FASTA; it does not add a gene link
to the shared cache. Syntax/help and mocked command-to-FASTA flow passed; this new
wrapper has not itself been live-tested. The underlying cart path was live-tested.
Taxon IDs come from official gene/scaffold page links or exact project metadata,
not numeric inference from the scaffold ID. The saved Ga0123349 inventory contains
analysis_project_id Ga0123349 with taxon_oid 3300012983.


## Verified multi-scaffold retrieval and live export limit (2026-11-06)

Bulk scaffold-ID export works independently of the stalled bulk Gene Cart upload.
Native IDs were selected from retained original-bundle mappings in cache.sqlite,
project IMG_3300028602 (Ga0265294), without restoring or downloading a full bundle.
Ten full scaffolds (90,530nt) downloaded together in9.16s on retry. The first
attempt had already validated FASTA but discarded it when cart cleanup saw the
same Remove Selected button repeated twice in one HTML form; this parser bug is
fixed. Cleanup failure now warns and is recorded in evidence rather than losing
validated downloaded sequences. Preexisting cart entries remain untouched.

A25-scaffold export returned HTML. Its visible provider message explicitly said:
"Max. 10 scaffolds can be selected." This is the synchronous scaffold-FASTA export
limit, distinct from the25,000-gene cart capacity. max_export_scaffolds=10 is now
stored in source_releases.json, and both the shared export_cart helper and short
CLI split longer requests accordingly. A retry of the25-scaffold set succeeded
as10+10+5, yielding25full contigs /102,031nt in45.33s. All25IDs, full lengths and
sequences matched the retained original-bundle records (case-insensitive).
Receipts: /home/tolstoy/DEEPCLUST.dir/reports/img_scaffold_set_test_20261106/validation.json
and reports/img_scaffold_set_25_test_20261106/validation.json. Failure logs retained.

The short CLI accepts @FILE with one exact scaffold ID per line, within the
explicit taxon: ./img-scaffold --config img-download.json TAXON @scaffolds.txt out.fna.
It deduplicates identical input IDs and writes one combined FASTA without overwriting
existing output. Settings/paths/credentials remain in external configuration.
Five cart tests (including repeated remove controls, cleanup failure preservation,
and25scaffolds split into three export requests) and14retrieval tests pass.

API documentation checked: https://sites.google.com/lbl.gov/imghelp/api lists
public genome/bin metadata APIs. https://sites.google.com/lbl.gov/imghelp/home/download
explicitly directs FASTA-sequence exports to Gene Cart/Scaffold Cart. The Data Portal
API tutorial documents discovery/restoration/download of files. No documented
public scaffold-ID-to-sequence REST endpoint was found; do not claim none exists.
The current downloader calls the normal CGI HTTP forms programmatically; it does
not require interactive per-contig clicks. Downloading OpenAPI JSON directly from
the server timed out; the rendered documentation was read via browser tool.


## DeepClust IMG acquisition provenance investigation (2026-11-06)

The primary DeepClust paper Methods reports publicly accessible source proteins
collected in March–April2022 (https://www.nature.com/articles/s41592-026-03030-z).
Its earlier manuscript explicitly describes sorting individually downloaded FASTA
files. The indexed author training presentation at
https://evomics.org/wp-content/uploads/2026/01/diamond.pdf lists March2022 IMG
categories: aquatic6,232,188,951; nonaquatic6,851,118,226; host-associated1,905,657,909;
engineered801,972,930 (sum15,790,938,016). The presentation URL currently returns404,
so preserve the distinction between indexed source evidence and a downloaded PDF.
These counts describe historical input categories, not proven coverage of all
current IMG releases, private projects, or nucleotide parent mappings.

JGI's official2020 webinar Q&A explicitly documents bulk FASTA downloads through
Genome Portal: https://mgm.jgi.doe.gov/2020/05/22/img-webinar-2020-may-19-sequence-similarity-searches/.
That supports the existence of a scalable file-based acquisition route. The exact
original URLs/commands used by DeepClust were NOT verified; bulk FASTA acquisition
through that route is an inference, not an established author-specific protocol.
The inspected primary authors' deepclust-data repository root/util listings contain
benchmark/analysis utilities; an original IMG download script was not located.
Publisher supplement and PMC fulltext downloads were unavailable in this session;
do not invent special JGI access, a direct sequence API or privileged collaboration.
The10-scaffold limit observed in live Scaffold Cart export is a limit of that
specific CGI export operation, not a limit on sequences within downloadable FASTA files.


## Large export failure and return to full-project caching (2026-11-06, latest policy)

The synchronous ten-scaffold route was explicitly rejected as too slow for this
workload. Do not continue optimizing it as the production strategy. Normal Workspace
import is fast: the340-ID preview took0.528s, commit0.902s; the named set was stored.
The Scaffold Set Fasta Export job deepclust_export_340_20261106 registered in4.724s,
started17:34:31 server time and failed17:35:03. Its official job error report says
Can't locate Bio/Perl.pm in @INC, SequenceExportUtil.pm line10, required from
Services/messageSystem/scaffold-fasta-export.pl line129. This is a missing provider
BioPerl dependency, not local authentication or missing-sequence evidence. Do not
resubmit identical jobs repeatedly. Evidence: reports/img_workspace_340_export_20261106/
job_status.json, job_error.txt and submission.json in the DeepClust workspace.
Workspace import followed the site's actual Workspace.js two-stage xml.cgi form:
header scaffold[TAB]set_name, preview selected_import, then importStep=2.

The user then explicitly requested returning to project bundles, re-downloading
previously available deleted genomes, keeping data for future reuse, and creating
protein-to-contig indexes. This supersedes all earlier scaffold-only and deletion
policies. Acquisition policy JSON and repository AGENTS.md were updated. Pass
--acquisition-mode whole_project explicitly; do not ask again for this authorization.
Keep complete source bundles or GFF/genomic FASTA pairs and all validated indexes.

IMG_cache/resume_full_projects_20261106/ preserves the previous policy and queue,
launch receipts and logs.81 deleted queue files (170,987,358,671 source bytes,
65project keys) were requeued from prior availability. The full existing plan has
183files /98project keys /276,684,098,666source bytes from113original-hit labels.
All seven existing restoration requests (702760–702765 and702767) became ready;
no duplicate restoration POSTs were made. This plan does NOT cover every expanded
member/taxon; broader discovery and the7,973taxon-mapping exceptions remain.

The downloader was restarted with durable retry_wait states for HTTP408/429/5xx
and network failures; --retry-seconds120 is explicit. A local regression verifies
HTTP500 then success, preserving the file until verified caching and bundle indexing.
Full GFF/FNA indexes are built by ProjectCache.index_project/unpack_bundle: gene
attributes -> exact GFF scaffold ID, then immutable FASTA byte offsets/full lengths.
A completed transfer is distinct from a completed index and a refreshed hit export.
Downloader launch: resume_full_projects_20261106/download.retry.launch.json.
Restore worker exits normally when all requests are ready. Cache is the existing
/netmnt/vast01/gp/home/tolstoy/IMG_cache; source objects and indexes are retained.

The Metaclust JGI queue is separate; this IMG restart does not mean its source
worker has resumed. Report that distinction rather than combining unrelated counts.

## Lakehouse target verified in the primary2026 plan

Official source https://jgi.doe.gov/mission/strat-plan-2026 is an application/pdf,
downloaded as catalogue/JGI_2026_strategic_plan.pdf (7,410,664bytes). Figure2 on
printed page5 (PDFpage7) visually specifies2027 for Develop and deploy JGI Data
Lakehouse / Implement Data Lakehouse for JGI and DOE partners. This date is in the
roadmap graphic and was absent from pdftotext's text layer; visual inspection was
required. It is a roadmap target, not a promised month/public gene-to-contig API date.
A2025LBNL article documents the earlier BERpilot (Oct/Dec2024), common search in
June2025 and MCP inAug2025; those milestones are not full IMG migration completion.
Do not claim no target date exists after reading only the2026announcement prose.


## Expanded input inventory started2026-11-06 21:18EST

The full IMG protein list has109,599proteins and5,996parsed Ga project labels.
A separate metadata-only audit runs under nohup using audit_img_restoration.py
without --original-only and with --batch-size10. Its root is IMG_cache/catalogue/
expanded_project_inventory_20261106/; inventory.launch.json and inventory.log
record the command/PID. This separate metadata database avoids write contention
with the large gene indexes being built in the main cache. It uses public Data
Portal file search, validates exact project grouping, and does not restore or
download source assemblies. Its purpose is extending discovery beyond the original
113-label/98-project plan and estimating broader acquisition coverage and bytes.
Parsed labels are not proven distinct available projects until the audit validates them.

The suggested BortonWrightonLabs/JGI-API-Request request-JGI-API.py was reviewed
read-only via GitHub. It searches file metadata and submits restoration requests;
it does not implement protein-to-contig mapping. It reads data_utilization_status
as if it were tape readiness, uses a flat restoration-ID payload, and does not
replace the current validated grouping/status/ID/checksum/index workflow. Do not
execute third-party download scripts with credentials without reviewing their code.


## Grouped ZIP fallback for single-file HTTP500 (2026-11-06)

Some ready files return HTTP500 from the documented single-file GET endpoint.
A grouped POST probe for 89885.assembled.gff returned HTTP200 application/zip
in1.09s; only its ZIP header was sampled, so this probe is not a completed file.
The production downloader now tries the official grouped ZIP endpoint after
single-file HTTP404/500/502/503/504. jgi_zip_transport.py sends the existing
organism_id / file_ids / top_hit context with api_version2 and send_mail=false.
Endpoint and timeout/chunk settings are external JSON. No tokens are logged.
The streamed transport ZIP is retained until the exact single member basename
and uncompressed source size match, then the common cache verifies source MD5
and SHA256 before immutable publication. Archive paths are never extracted.
Completed transport ZIPs can be reused; incomplete dynamic ZIP streams restart.
The ZIP is removed only after successful source publication. Persistent source
files/indexes remain cached. Local tests cover extraction+cache reuse, wrong
member rejection and MD5 rejection; existing retry and acquisition tests pass.
Full live fallback completion must be checked separately, not inferred from
HTTP200 or a growing transport ZIP. Launch receipt: resume_full_projects_20261106/
download.grouped.launch.json; logfile download.grouped.log. Eligible retries
are attempted before new ready files on each queue pass, with durable cooldown.

Live fallback verification completed2026-11-06 21:39EST:88682.assembled.fna
(file575e39fd7ded5e5e73214960,IMG_3300009529),1,839,384,648sourcebytes,
MD5 8066199e58026611c7a1ad79d21c49e6,was published through the grouped
endpoint after direct GET failure. Cache source_url records the grouped endpoint.
The transport ZIP was removed after validation; source FASTA remains cached.
Receipt: resume_full_projects_20261106/grouped_download.verified.json.
Other files still return HTTP500 through both endpoints; this is a working
alternative for some files, not a blanket fix for the provider's download failures.

## Automatic token renewal investigation (2026-11-06 22:22EST)

Read the Data Portal's current /static/js/main.cbda27ac.js and official OIDC
discovery https://auth.jgi.doe.gov/auth/realms/jgi-web/.well-known/openid-configuration.
Portal client is jgi-jdp, realm jgi-web. Its Keycloak adapter calls updateToken
using grant_type=refresh_token at protocol/openid-connect/token. Discovery
advertises refresh_token and offline_access, but this does not establish that
this client/account permits offline sessions or unlimited renewal.
Live device authorization probe returned unauthorized_client (flow disabled);
access-token-to-refresh-token exchange returned invalid_request (standard
token exchange not enabled for this client). Do not repeat these probes or
claim a copied access token can renew itself. No passwords/secret bodies logged.

Implemented scripts/deepclust/jgi_token_refresh.py with external JSON settings.
Requires one private original OAuth JSON response containing access_token and
refresh_token from an authorized login, NOT the UI's Copy My Session Token.
Three local tests pass: rotated refresh-token persistence/private atomic access
publication, recovery from persisted state, rejection preserving old files, and
access-token-only refusal. Renewal endpoint works in portal JS; server-side
renewal worker is NOT live-verified or started until initial refresh state exists.
It refreshes five minutes before expiry, retries network failures, stops on
provider rejection requiring login. A provider session maximum can still require
interactive sign-in; do not promise permanent unattended access.

One-time Chrome setup: open Network before reloading/signing into Data Portal,
filter token, choose the POST to /protocol/openid-connect/token, copy ONLY
its JSON response (not all network traffic/HAR) to a protected file
IMG_cache/credentials/jgi_login_response.json via the user's normal file transfer.
Do not paste credentials into chat. Import with --import-response PATH together
with explicit --state-file IMG_cache/credentials/jgi_oauth.json and --token-file
IMG_cache/jgi.token; use --watch under nohup and persist launch receipt.
Prepared command paths: catalogue/auth_investigation_20261106/renewal_launch_plan.json.
Store rotated OAuth state mode600, outside repos. Close the bootstrap browser
session tab to avoid racing token rotation between browser and server.

The user's second replacement at22:20EST was accepted with HTTP200 from
request702760; its access expiry is2026-11-07 10:19:53EST. The previous
replacement changed filemtime but still contained the expired token. Check
actual exp and an authenticated response rather than assuming mtime means renewal.
Downloader later observed building a full project index, no longer blocked
on the old token. Access-token reload remains independent of renewal worker.


## Live OAuth renewal verified and worker activated (2026-11-06 22:54EST)

The user provided credentials/jgi_login_response.json with access_token and
refresh_token. A forced standard refresh grant issued DIFFERENT access and
refresh tokens; authenticated restoration request702760 returnedHTTP200.
No credentials were printed. Private rotated state is credentials/jgi_oauth.json.
The refresh token expires2026-11-07 06:52:55EST; access token has fixed expiry
2026-11-07 10:19:53EST despite new issue time22:52:55. This suggests a session
ceiling; do not claim renewal removed the need for all future logins.

Critical scheduling lesson: refresh-token expiry(8h) precedes access-token
expiry(roughly12h), so checking access exp alone would miss renewal and lose
the session. jgi_token_refresh.renewal_deadline uses the earlier JWT exp,
recomputed after each rotation. Four tests now pass, including this case.
A nohup-equivalent detached worker launched; catalogue/auth_investigation_20261106/
renewal_worker.launch.json records itsPID/argv/log. It reloads private state,
renews five minutes before the earlier deadline, retries network failures and
stops on rejected credentials. Never re-import the old seed over rotated state.

The user explicitly dislikes manual browser/devtools credential extraction.
Do not make that the recommended recurring workflow. Standard OAuth refresh is
now live-verified but initial copied browser state remains a workaround, not
a JGI-documented durable CLI enrollment method. A supported offline/device/
service-client authorization or provider-recommended Globus transfer is needed
for a clean long-term solution; neither device nor token-exchange grants are
enabled for jgi-jdp in the live probes. Do not promise either without verification.


## Retry scheduling fix2026-11-06 22:58EST

A fixed fetchall list made the old download loop revisit retry_wait only after
the entire ready-file pass, causing waits above33minutes despite120s cooldown.
The user identified this delay. Replaced that list with download_candidates,
which re-queries eligibility after each completed attempt and alternates due
retries with new ready files. Oldest updated files go first within each class.
The120s value is a minimum cooldown, not a maximum latency promise: current
transfers/indexing and other eligible retry files can delay individual attempts.
The generator honors the overall deadline and avoids revisiting in non-watch mode.
Tests cover a newly failed file retried before the ready queue drains, fairness
for new files, cooldown/deadline, and HTTP500then-success cache/index publication.
Added DOWNLOAD_ATTEMPT lines naming previous_state for direct evidence.
Restart launch/log: resume_full_projects_20261106/download.fair_retries.*.
All verified objects, indexes, partials, restoration receipts and queued files
were retained; no new restoration submissions.


## Project109987 live availability check2026-11-06 23:00EST

Public img_file_list/?img_taxon_oid=3300012979 lists Ga0123348 as active,
Complete and Unrestricted. Both109987.assembled.gff(479,286,203bytes) and
109987.assembled.fna(1,471,841,903bytes) are RESTORED, dt_to_purgeNov19.
Authenticated request702761 returnedHTTP200,statusready,expiryNov19.
GFF already cached/verified; FNA returnsHTTP500 via direct and grouped download.
This does not establish withdrawal or missing biological data. Metadata readiness
is not proof that the serving backend can read the actual file. Evidence saved
in catalogue/project_109987_check_20261106/{inventory,restoration,summary}.json.
Do not automatically re-submit restoration for already-ready file based only on
HTTP500; preserve request history and diagnose service/file accessibility.


## Wider download/API failure2026-11-06 23:04EST

All42retry files then hadHTTP500; last verified download22:42:47EST. Public
img_file_list now also returnedHTTP500 although it worked earlier. Authenticated
restoration request702761 returnedHTTP200/readystatus. Download of already
cached109987.assembled.gff returnedHTTP401 with BOTH original browser access
token and renewed access token. Both access tokens unexpired; issuer/client/
audience/scope/roles/subject/session unchanged across renewal. Thus this is not
evidence of token expiry or a problem unique to the new renewal token. A provider
service/auth-validation issue is suspected, not conclusively identified. Do not
repeatedly ask for manual token replacement based on these results.
Receipt: catalogue/download_service_check_20261106.json contains no credentials.

Added explicit --failure-backoff-after5 --failure-backoff-seconds300 to the
download worker, external defaultsJSON, with regressionHTTP500twice ->backoff
->success. Current detached launch/log: resume_full_projects_20261106/
download.backoff.launch.json and download.backoff.log. Authentication failures
retain all pending files and use the existing60s watch poll. No queue data lost.


## Renewal/manual replacement conflict fixed2026-11-06 23:07EST

An implementation bug republished the old OAuth state's access token every
watch pass, which could overwrite a manually updated jgi.token. User had updated
token; worker's last token-file write was23:05:32EST. Stopped renewalPID1061946
and marked launch receipt stopped. Do NOT restart it against unmatched old state.
Now it does not rewrite unchanged access tokens, detects a mismatching manual
token before any refresh request, and checks again before publication for changes
during network renewal. It preserves manually replaced access tokens and exits
requiring matching OAuth state. Rotated refresh state is saved even if manual
replacement prevents access publication. Six regression tests pass, including
manual replacement before/during renewal. User was asked to save replacement
once more after stopping worker; awaiting that replacement. Download watch stays
running and reloads tokenfile. Do not infer a token renewal from filemtime alone.


## Fresh JSON response identified and imported2026-11-06 23:10EST

The user was updating credentials/jgi_login_response.json, not jgi.token.
Earlier checks looked only at the latter and missed the actual new input.
Always inspect BOTH credential inputs' timestamps and JWT issue/expiry metadata
without printing tokens when the user says updated/tryagain. At23:09:53 seed
response contained a token issued23:09:17,expires2026-11-07 11:05:43EST.
Explicit --import-response now publishes BOTH the private OAuth state and access
token before the normal watch guard; a new CLI regression verifies import
replaces an old session without forcing a refresh request. Seven tests pass.
The fresh imported token returnedHTTP200 application/octet-stream for the
previously cached GFF download control. This resolves the authentication block;
it does not by itself establish recovery of all priorHTTP500files.

Renewal restarted against matching new state with overwrite protection. Launch
receipt: catalogue/auth_investigation_20261106/renewal_worker.fixed.launch.json.
Download watcher unchanged, continues loading jgi.token each attempt. Do not
claim earlier401events necessarily meant a global download-service outage:
working fresh login demonstrates that authentication/session state contributed.
The public inventory500 and prior file500 observations remain separate evidence.


## Complete IMG / DeepClust catalogue comparison (2026-11-06/07)

User requested current IMG genome list versus all DeepClust IMG genomes. Do not
substitute the current BLAST-hit set. Full source f0 column of joined_with_index_
RowGroupFinal.parquet was scanned:19,388,011,922rows,13,977,237,406IMGprotein
rows. catalogue_deepclust_img.py uses Arrow kernels, threaded row-group chunks
and atomic SQLite checkpoints; input stat/schema/chunk identity prevents unsafe
resume and a process lock prevents duplicate scans. Original4workers expanded
to16on48CPU/376GBhost after a graceful checkpoint. Complete scan cache lives at
IMG_cache/catalogue/genome_comparison_20261106/deepclust_all/. Reuse it; do not
rescan19.39billionrows per BLAST or status query. Two parser tests pass.

Exact Ga labels:19,209projects,13,493,647,219proteinrows. Other records:1,526
unresolved legacy labels(470,745,065rows),2,054,759numeric identifiers without
verified parents(2,054,760rows),10,790,362loc-onlyrows. These sum exactly to all
IMG rows. Numeric fallback labels are generally protein identifiers, not proven
genome IDs. Keep them separate; do not call2millionlabels2milliongenomes.
Legacy labels may need official alias mapping; matching source prefixes alone
is not a verified parent mapping. Protein provenance gaps limit complete genome
identification, even when the full protein table was scanned.

Current IMG list uses standard authenticated Genome Search and Genome Browser
HTML table controls with the existing cookie jar, not credential extraction or
a guessed gene API. GenomeSearch/searchForm includes setJSObjects JavaScript
literal metadata (safe YAML parser handles this non-JSON syntax). Its normal
advanced query syntax is (category -- field [ value ]). Is Public criterion:
(sequencing -- t.is_public [ Yes ]). Per-domain queries use taxonomy/t.domain.
Default Genome Search hides viruses/plasmids/fragments despite the general
hideViruses preference displayingNo. The all-public search reports228,690,
but a broad export ends during metadata generation after~101s withHTTP200 and
no table; do not count that as a completed export. Split by offered domains.
Domain exports collectively match228,690; zero-result partitions require the
explicit server Final Combination:0 evidence, not an empty/unknown page.

Genome Browser TaxonList/taxonListAlpha needs an explicit domain. Without it,
it returns generic HTML, not all genomes. Normal Virus browser provides20,023
public records excluded by search. Browser route Plasmid:Archaea/Bacteria/
Eukaryota each returns the SAME1,185plasmids across actual plasmid domains;
validate and deduplicate taxon IDs instead of rejecting these responses.
Home-page TaxonList/taxonListAlpha2 links provide five metagenome categories;
choose the larger all-dataset link in each category, retaining its actual URL
parameters. CombinedAssembly includes785records:783Microbiome,2Bacteria;
validate Combined Assembly type rather than assuming only Microbiome domain.
Home displayed counts are older cached statistics, not live export totals.

The actual forms expose table-data URL on the same host (/mer/tmp/*.json);
follow only the URL provided by the page and never guess temporary paths.
Configure the normal GenomeList Redisplay with genome_field_col values
t.submission_id,t.analysis_project_id,t.sequencing_gold_id,t.is_public.
Row wrappers use#==#. Browser column8isSubmissionID,9isGa,10isSequencingGp;
search defaults order8and10oppositely. Both useTaxonID6,Type7,Public11.
Keep raw public JSON and checksums; unknown schemas fail validation.
All snapshot rows must have numeric taxon IDs and PublicYes.

Tools: download_img_genome_list.py (--mode search|browser; cached verified
partitions reused), merge_img_catalogues.py, compare_img_project_lists.py.
Search snapshot228,690 plus browser snapshot242,062 yields249,898 unique
public datasets (21,208additional taxa). The merged catalogue validates Ga/domain
identity on overlaps. Current dataset types include metagenomes, isolates, MAGs,
viruses and plasmids. Fresh GOLD XLSX exports are separately cached under
current_gold; GOLD links alone are NOT proof of active current IMG membership.

Final root: IMG_cache/catalogue/genome_comparison_20261106/.
current_img_all/current_img_genomes.tsv:249,898publicdatasets,248,687Ga IDs,
1,211datasetswithoutGa. comparison/:19,205sharedGa IDs,4DeepClust-onlyGa IDs,
229,482current-onlyGa IDs. Four absent IDs:Ga0006864(12,239proteinrows),
Ga0455834(19,098),Ga0480442(611,528),Ga0480448(353,065). They are absent from
this current public snapshot; this is not proof that archived files are gone.
Current-only means no identifiable Ga match, not proof of protein absence when
legacy provenance is unresolved. A Ga match does not establish sequence or
annotation-version identity. All set/cardinality and row-accounting validations
passed. Archive in DeepClust workspace reports/img_deepclust_catalogue_
comparison_20261107.zip includes complete lists, summary, README and checksums.


## Hit-project descriptor export (2026-11-07)

Use describe_img_hit_projects.py with explicit --hits, --audit, --img-catalogue,
--gold-db, --queue and --output. It joins the current run IMG proteins to cached
public IMG and GOLD analysis/sequencing metadata using exact project labels.
Export protein counts, direct-subject counts, project names/types, taxon and GOLD
IDs, SRA/BioProject/BioSample/GenBank identifiers, available ecosystem fields,
assembly sizes/gene counts and dated file availability. Leave absent metadata
blank and label unresolved projects explicitly. Do not export contact metadata.
Counts refer to cluster-expanded input proteins, not independent BLAST subjects.
The TSV is sorted by protein count; a JSON sidecar records inputs and coverage.
Availability comes from the dated inventory audit; it is not a fresh provider
restoration check. This export does not enroll additional projects for download.


## General searchable IMG/GOLD metadata snapshot (2026-11-07)

This is independent of any BLAST hits. build_img_metadata_search.py accepts
explicit --gold-db, --img-catalogue and --output, copies the complete GOLD
SQLite metadata and adds the validated complete public IMG snapshot and
FTS5 project_search. Atomic .building.sqlite publication follows count-sum,
full-text sample and quick_check validation. Canonical cached snapshot:
/netmnt/vast01/gp/home/tolstoy/IMG_cache/metadata/img_gold_search_20261107.sqlite
(2.3GiB). Counts: current_img249898,analysis_projects460567,
sequencing_projects637738,project_search1348203. Search rows include distinct
record kinds, so they are not unique projects. GOLD also includes historical
and non-IMG records; query current_img for current public IMG membership.
Raw GOLD metadata remain available, but contact fields are excluded from FTS.
search_img_metadata.py requires --db,--query,--kind and --limit. Kinds:
current_img,gold_analysis,gold_sequencing,all. Querygroundwater,current_img,
limit3 live-tested. Source snapshot paths and counts are stored in the
snapshot table and JSON sidecar. Existing GOLD metadata are reused; this
build does not download assemblies.


## Validation/provenance audit (2026-11-08)

A dated extraction count must not be reported as current cache coverage after
additional project indexes complete. Audit current exact gene/contig/file/index
relations read-only and distinguish eligible relations from newly extracted and
validated nucleotide sequences. A missing local project alias is not proof that
the project is unidentified or unavailable remotely. Dated inventory flags for
tape/file discovery are not live readiness; a fully cached restoration queue
covers only enrolled files. Do not infer all remaining protein blockers from that
queue alone. Current and frozen counts, dated inventory subclasses and validation
limitations are consolidated in records.validation_provenance_audit.


## IMG/VR parent-project acquisition (2026-11-09)

Whole-project acquisition for exact IMG/VR proviral parents is now implemented in
acquire_imgvr_parent_projects.py with an external job configuration. The active
batch root is IMG_cache/imgvr_parent_projects_20261109; its request, plan,
restoration queue, status and nohup launch receipts are separate from the older
shared-cache queue. Whole source projects and indexes are published to the shared
IMG_cache. Consult this batch as well as the old queue for current IMG status.
All numerical project/protein/scaffold/file counts are recorded in the existing
data/project-evidence.json rather than a separate repository statistics file.

The taxon-filtered img_file_list endpoint exposes newer files under exact
gold_analysis_project_id/gold_id fields, even where the older analysis_project_id
field is absent. Full bundles can be named exactly <taxon>.tar.gz without a
file_type=download_bundle flag; exclude suffixed genome-bin archives. Confirm
project/taxon identity and prefer functional_annotation GFF over feature-only GFF.
The parent resolver inventories all projects before waiting on tape, preserves
request identities, and extracts only matching original scaffold IDs/taxa.

A fresh protected jgi_login_response.json is not itself the token used by workers.
Import it with jgi_token_refresh.py to atomically update OAuth state and jgi.token,
then run the authorized refresh watcher. Never print token values. Use actual
authenticated restoration/download responses as access evidence rather than a
public status endpoint or local expiry inspection alone.

The new session was imported and actual full-file transfers succeeded. The
request_archived_files service returned HTTP500 for the bulk submission and
subsequent single-project probes. Complete authenticated request-history reads
showed no new request for the bulk failure before isolated submissions. Single
failures remain submission_uncertain in the batch journal; do not describe them
as provider-registered tape requests. Preserve uncertainty and reconcile history
before retrying; ready-file transfers continue independently. Exact file counts,
source-byte totals, per-project outcomes and target mappings remain in the one
consolidated evidence file.


## Restoration retry and capacity diagnosis (2026-11-09)

A fresh authorized retry with the minimal documented payload still failed with a
generic HTML HTTP500. The publicly served browser client uses /filerestore/ rather
than the tutorial's /request_archived_files/; that route also failed and is not a
validated workaround. Authenticated whoami/history and downloads remained usable.
The browser gates restoration on available_disk_space separately from the user's
daily quota; live capacity reporting established a provider staging-space blocker.
The generic response did not reveal its internal exception. Detailed steps,
limits, trace-ID handling and the absence of a documented user-side cleanup
control are in the linked restoration-diagnostics reference. No local cache
cleanup was performed or authorized as a solution to this provider-side problem.
Numeric results and diagnostic receipts are consolidated in project-evidence.json.


## Globus receiver verified (2026-11-09)

Official CLI authorization succeeded as tolstoy@nih.gov. Separate Connect Personal
registration completed for collection c9eb4d32-dc54-11f1-8b1d-0affd629e535,
name tolstoy-cbbdev12-IMG-incoming. The detached receiver runs on cbbdev12 and
exposes only /netmnt/vast01/gp/home/tolstoy/IMG_cache/globus_incoming with
read/write enabled and sharing disabled. Connected status and authenticated
directory listing were verified. Existing cache objects and credentials are not
exposed. No JGI Globus staging/transfer has yet been demonstrated, and the earlier
provider restoration-capacity blocker is not proved bypassed. See repository
docs/globus-jgi.md for explicit installation paths, monitoring and cache import.


## Globus staging isolated from receiver failure (2026-11-09)

Only the existing IMG/VR parent-project batch is authorized; catalogue-wide source
acquisition was cancelled before launch. The complete pinned IMG/VR release is
already cached. A real browser-submitted tutorial transfer into the private VAST
receiver succeeded, confirming external receiving access.

The correct JGI username validation route is /globus/user_id/?username=..., which
resolved tolstoy@nih.gov to the expected identity. Both the browser's /filedownload/
route and the documented /download_files/ route failed for Globus staging. A fresh
controlled retry against /download_files/ succeeded as an ordinary grouped ZIP
request but returned generic HTML HTTP500 when only globus_user_name was added.
The same restored GFF and exact inventory context were used. This isolates JGI's
Globus staging branch; it does not reveal the backend exception. JGI reported zero
staging capacity and unused personal quota. No new staging request was confirmed.

Receipts, paired trace IDs, complete task receipt and fingerprints are referenced
in data/project-evidence.json records.jgi_globus_diagnostics; operational guide is
docs/globus-jgi.md. Do not blindly retry POSTs, ask for another token without an
authentication failure, or remove local cache data. Web and CLI collection consent
are separate; a CLI ConsentRequired error is not JGI's staging HTTP500. The public
tutorial path is /home/share/godata/, not /share/godata/.


## Targeted host-scaffold refresh (2026-11-09)

The complete selected IMG/VR viral release remains cached. Cache-only refresh of
the existing expanded-hit mapping recovered additional full original scaffolds
from newly indexed IMG/M projects. Aggregate totals and artifact fingerprints are
in records.imgvr_host_refresh_20261109 in the one data/project-evidence.json file.
Current output is imgvr/resolved_20261109/ beside the frozen resolved_20261107/
result. protein_to_nucleotide.tsv and viral_records.fna reuse the frozen originals;
new full original scaffolds and every input alignment/protein field are in
host_scaffolds/full_contigs.fna and host_scaffolds/protein_to_contig.tsv. The
unresolved_original_scaffolds.tsv and summary.json reflect refreshed coverage.

Validation checked each found IMG contig ID against the IMG/VR original scaffold
and its explicit taxon/project, then checked exported FASTA lengths and uppercase
SHA-256 against mapping receipts. No found row failed these checks. Existing
recoveries were retained. This remains identifier/sequence-integrity validation,
not supplied-AA equality or translated-CDS validation. The selected acquisition
is limited to the original parent-project batch; it does not acquire all source
projects in the complete viral catalogue.


## NIH identity, activated credentials and support correspondence (2026-11-09)

The user's current identity instruction is tolstoy@nih.gov for JGI, Globus,
notifications and replies. Historical alternate contact metadata is not a reason
to select another account. A newly uploaded login response was validated and
activated after verifying/stopping only the recorded renewal watcher; detached
renewal was restarted and download/index workers were preserved. Authenticated
whoami now identifies the intended NIH account. The small authorized Globus
retry still failed and no provider request was registered, so the earlier account
mismatch does not explain that retry. See the shared restoration-diagnostics
reference for activation, history reconciliation and archive-banner semantics.

The user authorized a support email to JGI and then requested a copy at the NIH
address. Both submissions were accepted by the local NIH relay. This is not proof
of recipient delivery or a reply; the mail log is not readable by this account.
Server SMTP does not automatically populate the user's mailbox Sent folder.
Private messages/receipts remain under the batch's globus/support_mail directory.
No credentials were included. Record future correspondence without duplicate
sends; do not infer authorization for additional support messages. Numerical
results, trace IDs and receipt fingerprints are consolidated in project-evidence.json.
