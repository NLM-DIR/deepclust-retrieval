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


## Full-cache volume and fresh hit audit (2026-11-07)

Live public inventory returned42/42 files, no pagination, at11:37EST. Most
recent listed corrected all-sequence release is IMG_VR_2022-12-19_7 (v4.1).
Five source files total85540445801B (85.54decimalGB): nucleotide gzip
48319030883B,protein gzip31477831962B,sequence metadata5047197637B,host
metadata696380987B,README4332B. Metadata5743582956B already cached; additional
sequence download79796862845B (79.80GB). Separate high-confidence subsets
and historical releases are not needed for a complete all-sequence cache.
All42historical inventory entries sum322744096793B; deduplicating published
MD5+size gives248277147645B. These are source-file bytes, not uncompressed
FASTA or derived protein-membership index sizes. Those remain unmeasured.

Current ZIP->unpacked temporary->cache-fetch-copy import can peak at
182178507567B for all five assets. A future direct-object import avoids the
extra source copy and reduces that bound to133859476684B. Budget~200GB
working space with the existing import, plus derived indexes/decompressed
sequences if retained. No large sequence files downloaded during this audit.

Current v4.1 nucleotide file63a22c0c3b5d0133c73fb093 reportsBACKUP_COMPLETE.
Official v4 file632a1b312de7c323533daabd isRESTORED and has EXACT SAME published
size and MD5 e37e6a541e10a75a88577763f75fc9cd. The official v4.1 README also
states nucleotides are unchanged. It is a valid identical-byte source with
explicit logical release/source-file provenance; this is not sequence remapping.
The corrected v4.1 protein FASTA isRESTORED and must not be replaced by v4's
uncorrected protein FASTA. Preserve published checksums and source inventory.

Freshly scanned all174543 input rows and both sseqid/member_id columns for
IMGVR/IMG_VR/UViG prefixes (case-insensitive):0explicit direct subjects,0unique
explicit members. GPD uvig IDs are a different source. Hidden overlap of ordinary
IMG genes with IMG/VR remains unestablished without an official gene/scaffold
crosswalk. Provirus records contain viral regions, not complete original host
scaffolds; full host context still requires the original IMG/M assembly.

Evidence: IMG_VR_cache/catalogue/inventory_size_audit_20261107.json and
full_cache_size_audit_20261107.json; repository evidence in data/project-evidence.json (records.imgvr_cache_volume). Primary live inventory URL is
https://files.jgi.doe.gov/search/?datasets=Custom_MPI-IMG_VR&api_version=2&x=50.


## Exact IMG/VR membership counting (2026-11-07)

Official corrected v4.1 protein headers retain a native IMG gene identifier:
`IMGVR_UViG_3300003761_000017|3300003761|Ga0055535_10026212`.
The three fields are UViG, IMG taxon, native gene. Another observed form is
`IMGVR_UViG_2265129007_000001|2265129007|2265142156` (numeric gene).
These can be joined to DeepClust's native suffix after `_JGI_` and the optional
Aquatic_/NON_Aquatic_ biome prefix. Do not derive genes from scaffold prefix
lengths: those lengths vary. No sequence similarity search is needed for this join.

New `count_imgvr_membership.py` builds a reusable Parquet header index from the
published protein gzip or its stored member in a growing official JGI ZIP. It
checks gzip CRC and published compressed MD5 before marking the index complete.
It then joins every DeepClust IMG row, reading only the ID column, and exports
all matching accession/gene/UViG/taxon links plus distinct protein/native-ID/UViG
counts. Ga IDs and numeric IDs establish exact native-ID overlap; multiple
taxon assignments are separately flagged as provenance ambiguities. Legacy
name matches remain candidates. Protein count is distinct accession count,
not the number of one-to-many links. Identifier overlap does not claim identical
amino-acid sequences across annotation releases.

Running job: IMG_VR_cache/catalogue/deepclust_membership_20261107/launch.json.
Results: status.json, protein_index_ready.json, protein_headers/*.parquet,
matches.parquet, counts.json. Initial index extraction consumes the actively
written ZIP through an open descriptor, so it also survives the downloader's
post-verification unlink. Incomplete indexing is rebuilt on restart; a completed
index is reused only with the same input path/release/bytes/MD5/member identity.
All input/output/executable/resource paths and release/checksum inputs are
explicit launch arguments. Runtime batching and heartbeat defaults are external.

The full-cache helper `img_vr_full_cache.py` is now running. It reuses the three
verified metadata objects and fetches the corrected protein and identical-byte
restored nucleotide assets. Direct download falls back to the official grouped
ZIP. Immutable object publication requires MD5/size and SHA256 validation. It
avoids the old import's extra source copy; the optimized source+ZIP working
bound is approximately133.86GB, plus derived indexes. No current-example prefix
count should be substituted for the full DeepClust native-ID membership count.


Real-data join validation: DeepClust rowgroup0 contains169125rows,102434IMG
rows. Joined to the first53500000indexed IMG/VR protein headers, it yielded
4distinct exact native-ID matches and2legacy candidates. Examples:
Environmental_JGI_Aquatic_Ga0114918_100149168 ->
IMGVR_UViG_3300009149_007881, taxon3300009149;
Engineered_Metagenomes_JGI_Ga0066906_100034461 ->
IMGVR_UViG_3300004634_000285, taxon3300004634.
These diagnostic counts are NOT the final full-set overlap or an estimate.
Receipt: catalogue/deepclust_membership_20261107/diagnostic/counts.json.
The complete sequence-information table has15677623viral records,110370distinct
taxa and220802480annotatedCDS. These are catalogue totals, NOT DeepClust counts.
Receipt: catalogue/sequence_metadata_totals_20261107.json.
All116repository tests passed, including fournew IMG/VR tests; GitHubCI for
bf5c80c passed. Repository commitbf5c80c contains the full-cache and count tools.


Full corrected protein gzip finished downloading and verified12:18:43EST;
nucleotide download then started. Full header index completed12:19:24EST:
220799163FASTA records (202345353Ga native IDs,10047122numeric,8406688legacy),
884Parquet parts. Published compressed MD5 passed; gzip CRC/EOF passed.
This is3317fewer records than the sequence metadata's annotatedCDS total;
do not equate that metadata statistic with actual FASTA membership or claim
its cause is known. An additional full compressed-file scan found2264gzip
magic-byte candidates, only one plausible printable FASTA gzip stream (offset0).
Receipt: catalogue/protein_gzip_header_audit_20261107.json. Counts use the
actual verified FASTA. Future imports explicitly reject trailing/concatenated
gzip input rather than silently ignoring further members; this guard has a
separate regression test. Five focusedIMG/VR tests passed after that change.
Full DeepClust exact-ID join started after index publication; final counts
must come from counts.json, never the partial match-file size or diagnostics.


## Full DeepClust IMG/VR identifier-overlap result (2026-11-07 12:36EST)

Complete scan of DeepClust's ID column (19388011922total rows,13977237406IMG
rows from the independent complete census) against the corrected v4.1 protein
header index finished12:36:17EST. Exactnative-ID class:44157477distinct DeepClust
IMG accessions/native genes,44209929gene-to-UViG links,7667460distinct UViGs.
Legacycandidate class:2258414distinct accessions,2260689links,317049UViGs.
Cross-taxon ambiguous class:25798distinct accessions,51596links,6912UViGs.
The44157477count is the single-taxon mapping-evidence class. Protein membership
is a separate question: ALL44183272exactGa/numeric-ID matches are present,
including25795withmultiple taxon assignments. These map to7673734viral records.
The2258417legacy-ID candidates include3cross-taxon ambiguities. A total25798
accessions have ambiguous taxon provenance; this is an overlapping flag, not a
third disjoint protein-membership class. Use membership_counts in summary.json
and membership_counts.tsv for the requested protein counts. counts.json/counts.tsv
from the initial run retain the original mapping-evidence classification. Do not
state that the entire IMG/VR catalogue is present in DeepClust or infer absence
for nonmatching identifiers from other annotation releases. No AA comparison
or similarity remapping was used. Native-ID -> UViG is an official header link.

Final mapping: catalogue/deepclust_membership_20261107/matches.parquet.
Raw counts: counts.json; readable TSV: counts.tsv; annotated/provenance summary:
summary.json. Repository evidence is consolidated in data/project-evidence.json
(records.imgvr_deepclust_membership and tables.imgvr_membership_counts). Matching links preserve
accession,gene,uvig,taxon,kind,evidence. All46522214mapping rows are retained;
46441689unique accessions across the three disjoint evidence classes.
The full official FAA index has220799163membership records,220413380unique
native gene IDs,15676664viral records with protein headers. Metadata's viral
record count15677623is959higher; do not assume every metadata record has FAA
entries. Counting used the actual checksum-verified protein FASTA.
Full join+aggregation took~16min54s after the header index was completed.
The reusable header extraction took~24min31s, overlapping download. Full
nucleotide cache acquisition remains a separate detached job.

Final strong-ID membership comprises44176873Ga identifiers (44151078single-taxon +25795multi-taxon) and6399numeric identifiers. Thus44183272total exactGa/numeric identifiers;2258417legacy-name candidates. Mapping artifact46522214rows/1065708926bytes;SHA25623dab8f2bd61fe1e27ffd3ff7ecd0e25e2820d2d9c0c5f002c620c76a7cea237. Future counter output includes both membership_counts and mapping-evidence counts, with a regression assertion that taxon ambiguity does not remove exact identifier membership.


## Complete cached nucleotide indexing and batch resolver (2026-11-07)

Implemented imgvr_nucleotide_index.py, imgvr_cached_contigs.py and native
src/deepclust/fasta_fai_tee.cpp. The build uses explicit pigz/bgzip/native helper
paths and resource settings; extraction takes explicit samtools/input/output/
protein-index/nucleotide-index/release/ID-format settings. Runtime defaults are
external JSON. See references/batch-cache.md for complete reusable CLI commands.
All source assets remain cached; no uncompressed whole FASTA is retained.

Production nucleotide index completed13:48:24EST:15722824physical FASTA records,
15677623distinctUViGs,15677623metadata rows,0records without metadata. Extra45201
physical records represent multi-contig UViGs/bins. Index location:
IMG_VR_cache/indexes/IMG_VR_2022-12-19_7/; ready.json gates extraction. BGZF
48376552223B,FAI1287659311B,GZI40168472B,DuckDBcatalogue897855488B:50.60GB
additional derived storage, with original release assets retained. A native
stream builds64-bit FAI offsets while preserving source FASTA bytes. CRC-aware
source decompression and BGZF writing must both succeed. Compression-ready
receipt permits reuse after catalogue-stage failure; exclusive locks prevent
simultaneous publication. No source downloads occur during extraction.

A real sparse verification compared the first5594-nt record byte-for-byte with
the original downloaded nucleotide gzip:identical. Source/index SHA256 of that
sequence4cffbbb5b00f2f89ebb1f760aa3192329f16ea10630bd4409c941eefa36ce1f9.
Receipt:index directory/sparse_validation.json. Fixtures cover multi-BGZF-block
random access,CRLF/missing finalnewline,invalid wrapping,failed-pipeline atomic
publication,index reuse,all BLAST columns/duplicates,one-to-many links,missing
protein/nucleotide IDs,taxon mismatches,legacy/ambiguous and genome-bin cases.

Fresh BLAST audit:156unique directIMGsubjects;33exactGa-ID matches,3legacy-name
candidates. Expanded members109599uniqueIMGproteins;8564exactGa/numeric native
IDs (8563Ga+1numeric),632legacy-name candidates. All36direct matched subjects
also occur among expanded members. Prior0IMGVR-prefix result was NOT the true
IMG/VR membership count. Audit:catalogue/blast_hits_20261107/protein_to_uvig.tsv.

Final outputs use nucleotide_by_db/imgvr/direct_resolved_20261107/ and
resolved_20261107/. Direct input671rows/670unique subjects preserved;36complete
viral records,814956nt exported (33exact+3candidate proteins). Expanded input
174543rows/174305unique proteins preserved with every alignment/cluster/AA field;
174551mapping rows because8extra one-to-many links. Matched9196proteins total,
exported8075records/164766188nt.8034records are full viral contigs;41records are
proviral regions. No selected UViG is a multi-contig bin, and no selected gene has
cross-taxon ambiguity. Candidate DNA was explicitly included and remains labeled.

Full-contig records cover8531exact and625legacy-candidate proteins. Proviral
regions cover41exact and7legacy proteins;8exact proteins overlap the full-contig
set. Exact same-taxon/same-scaffold whole records already supply those8parents.
An independent search of the entire cached sequence metadata found exactly these
8complete parents, and no additional whole-parent records for this hit set.
Optional --img-cache looks up the original GFF gene/scaffold relation with the
explicit IMG/VR taxon (project-column imgvr_taxon), never a homologous sequence.
It supplied3complete host scaffolds for5additional exact proteins.35proteins
remain without a full original scaffold (28exact+7legacy), while their viral
regions are available. They are listed in unresolved_original_scaffolds.tsv.
Do not count all48proviral proteins as unresolved:8parents are already present
in IMG/VR and5more in IMG/M. Host-scaffold links/FASTA are in host_scaffolds/.

By default legacy/taxon/contig candidates are not exported. --include-candidates
exports explicitly labeled alternatives without asserting a unique source.
Protein->multi-contig UViG membership alone cannot identify an individual bin
contig; this is marked multiple_contig_candidates/imgvr_contig_ambiguous and
excluded from unambiguous DNA resolution. Proviral regions are never called full
original scaffolds. The source taxon/scaffold/coordinates/topology are retained.

Both final batches were rerun with --resume after replay receipts explicitly
recorded parser mode from the original launch command (headerless and input_kind).
All original BLAST field values and row multiplicities were independently checked;
one-to-many output multiplicities were accounted for. Final summary/report copies:
data/project-evidence.json (records.imgvr_blast_retrieval). 120 tests passed locally after the final
implementation. Source docs:docs/imgvr-retrieval.md. Live source/index receipts
and run summaries remain authoritative for current status.


## Validation/provenance audit (2026-11-08)

Exact native-ID membership is not amino-acid equality. The example resolver did
not compare the supplied proteins to the IMG/VR FAA or translate every CDS. It
checks header membership, taxon agreement, ambiguity, full nucleotide IDs, lengths
and checksums. Preserve these as separate validation levels. Frozen IMG/M and
IMG/VR mapping sets must be joined by accession before adding recovered-protein
counts; host fallbacks may already be in the shared-cache set. Reconcile full
scaffolds separately from region-only records and exclude labeled legacy
candidates from verified exact-ID unions. All numerical audit results and the
artifact manifest are in records.validation_provenance_audit in the one evidence
file, rather than separate repository reports.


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
