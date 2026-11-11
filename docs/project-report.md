---
title: "DeepClust project: installation, capabilities, results and retrieval problems"
author: "Prepared for tolstoy@nih.gov"
date: "Updated 2026-11-11"
geometry: margin=0.8in
fontsize: 10pt
colorlinks: true
---

# Full-contig retrieval workflow

The project retrieves full original nucleotide contigs from protein accessions.
The downstream search is TBLASTN against those full contigs. Source files are
cached for reuse; outputs preserve original BLAST columns, protein sequences,
duplicate rows and exact source identifiers.

## Complete scheme: query proteins to full-contig/protein pairs

![Figure 1. Data flow between query/search files, reference databases, provider metadata and sequence caches, and linked FASTA outputs. Final consolidated FASTA packaging remains the contract described below.](../figures/data_flow.png)

The data-flow scheme is also available separately as [a standalone vector PDF](../figures/data_flow.pdf), [PNG](../figures/data_flow.png), and [zoomable SVG](../figures/data_flow.svg). Arrows name the identifiers, sequence data and relationships passed between stores.

The main route searches representatives, then retrieves complete cluster members
from Parquet. It does not search all 19.4 billion members individually. Each
expanded member is a cluster-associated candidate: the original HSP score,
E-value and coverage describe the searched representative, not a newly computed
alignment of every expanded member. No coverage cutoff is added.

| Stage | Implementation and inputs | Durable result |
|:--|:--|:--|
| Query and search | Protein FASTA with stable query IDs; `search_diamond_shards.py`; explicit engine, database-volume list, thresholds and resources | Copied `query.faa`, SHA-256, run manifest, one receipt per shard; merged `diamond.tsv` and labeled `diamond.with_headers.tsv` |
| Cluster expansion | `LOGAN.expand_diamond_hit_clusters.py`, hit manifest, full sequence Parquet and cluster index; `sseqid` is verified as the representative/cluster key | Every input hit column plus `cluster_id`, `member_id`, `member_sequence`; Available index counts/row groups checked; keys missing from the index confirmed in sequence Parquet |
| Source jobs | `prepare_nucleotide_jobs.py`; route by member accession, retain source provenance and source-specific identifier rules | All expanded rows in provider `hits.tsv`; unique accession/AA retrieval tasks in `proteins.tsv`; source manifest and checksums |
| Resolve and retrieve | Provider-specific official mappings, cached source metadata and full-sequence records; cache misses use the routes in Figure 2/table below | Supported one-to-many protein-to-parent links, source release/version, full records, evidence and typed unresolved reasons |
| Export relationships | Common provider task exporters and `export_nucleotide_hit_rows.py`; IMG/VR and IMG-specific mapping exporters retain their native evidence columns | Mapping TSV, full nucleotide FASTA, original hit rows with sequences or paths and status/reason; unresolved rows are preserved |
| Final FASTA pairing | Link expanded AA sequences to recovered full nucleotide records by exact identifiers | Protein FASTA + nucleotide FASTA + a relationship table; this final cross-provider packaging is a contract, not a claim that a universal consolidated FASTA exporter already exists |

The worked example has one 609-aa query, 671 HSP rows, 670 representative/cluster
IDs and 174,305 unique expanded proteins. Its 174,543 expanded rows preserve the
second HSP for a 238-member cluster; they are not 174,543 distinct proteins.
The coverage rerun retains the same original alignments and appends `qlen`,
`slen`, `qcovhsp`, `scovhsp`. Existing source retrieval exports cover different
dated snapshots; the scheme does not imply that every expanded protein already
has a recovered parent or that every source has a complete resolver.

## All data sources and reusable cache layers

![Figure 2. Provider routes, reusable metadata/source/sequence caches, and the separately authorized similarity-candidate path.](../figures/provider_cache_scheme.png)

Every observed source group is represented: NR, IMG/M, IMG/VR within IMG,
MGnify, Metaclust, AGNOSTOS, MetaEuk, TOPAZ, MGV, GPD, SRC, MERC, and NovelFams
(NOVH3AHU and NOV2M07A). Tara is reached through contributing sources; it is
not a separate retained source prefix. A metadata catalogue, a protein-parent
mapping, a staged download, and a verified full nucleotide record are different
checkpoints. A cached release can still lack original host scaffolds or exact
historical protein occurrences.

For compact paths below, the aliases describe the current installation, not
script defaults. New BLAST runs receive explicit new output/configuration paths.

```text
C = /netmnt/vast01/cbb01/tolstoy
G = /netmnt/vast01/gp/home/tolstoy
D = C/deepclust/extracted/DeepClustParquet/DeepClustParquet
R = C/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db
L = /home/tolstoy/LOGAN.dir
```

| Source and current cache root | Mapping/source data reused before transfer | Retrieved record and remaining boundary |
|:--|:--|:--|
| NR: `C/NCBI_ID_cache/nucleotides/`; public request cache `R/cache/`; state `R/nr/` | Internal ID/ID2 where supported; public protein `coded_by`, IPG and ELink fallbacks. Versioned nucleotide FASTA and JSON receipts are reused | Complete versioned nucleotide records. Internal/public mapping and sequence-retrieval fallbacks are separate; do not silently select one of several official occurrences |
| IMG/M: `G/IMG_cache/` | Project inventories/aliases in `cache.sqlite`; searchable IMG/GOLD metadata; permanent `protein_contig_mappings.sqlite`; retained source objects and targeted official mappings | Exact full scaffold via the shared sequence cache or direct export (ten scaffolds/request, three requests in parallel). No cart workflow or project-wide gene indexing |
| IMG/VR: `C/IMG_VR_cache/`, with host-context reuse from `G/IMG_cache/` | Release inventories/objects, corrected protein-header membership Parquet, UViG metadata and BGZF nucleotide indexes under `indexes/IMG_VR_2022-12-19_7/` | Exact catalogue records and original host scaffolds when available. Proviral regions, multi-record bins and ambiguous membership remain explicitly distinguished |
| MGnify: `C/MGnify_cache/` | Complete pinned `mgy_proteins_metadata.2026_07.parquet`; selected-ID `occurrences.2026_07.sqlite`; historical 2019_05 metadata/header matches; HTTP/assembly files and byte indexes in `cache/` | Official MGYP occurrence to ERZ/MGYA/contig. Pipeline v5 uses contig requests; v4.1 reuses complete processed assemblies. Metadata-release misses are not equivalent to missing sequence files |
| Metaclust: `C/Metaclust_cache/`; also shares IMG and AGNOSTOS/Tara assets | INSDC/UniParc/GenBank/IPG/PATRIC relationships; OM-RGC metadata and SQLite lookup; original source FASTAs, URL responses and JGI inventories/queues | Full exact source records. Source/version, assembly-to-contig and historical JGI mapping gaps remain reportable; a protein/genome identifier alone is insufficient |
| AGNOSTOS: `C/AGNOSTOS_cache/` | Original-data maps, contextual SQLite/catalogues, retained full-release metadata, exact source assets; GTDB/NCBI assembly reports; Tara/GOS/HMP/OSD/Malaspina source records where available | Exact original contigs/records where relationships survive. GOS supplies original reads. HMP similarity searches use separate BLAST stores and retain candidate labels |
| MGV: `C/MGV_cache/` | `catalogue.sqlite`, release metadata/membership, `cache.sqlite`, checksum-addressed `objects/` and readiness receipt | Full viral catalogue records; original host flanks are not guaranteed |
| GPD: retained `R/gpd/` assets/state and request objects in `R/cache/` | Published catalogue membership, cached HTTP/FASTA assets and nucleotide record index | Full viral catalogue records. No dedicated provider-wide GPD cache is established; original bacterial host context is a separate requirement |
| MetaEuk: `C/MetaEuk_cache/` | Original2019_11 Tara source inventory, exact target IDs, immutable assembly objects and `cache.sqlite` | Complete original Tara contigs. A protein ID can contain more than one run accession; use the parsed target-source identifier |
| TOPAZ: `C/TOPAZ_cache/` | Official OSF inventories/checksums, selected assemblies in `assemblies/`, annotations in `annotations/`, and catalogues | Exact original contigs where local source mappings are supplied; a general automatic all-source resolver remains incomplete |
| NovelFams: `C/NovelFams_cache/`; state in `R/novh3ahu/` and `R/nov2m07a/` | Selected official release metadata and immutable objects; original-name assets, assemblies and recovered contigs. NOVH3AHU uses UHGG/GMGB; NOV2M07A uses GEM | Exact parent mapping is required. Selected UHGG recovery is implemented; GMGB/GEM gene-to-contig gaps are not fixed by knowing a genome accession |
| SRC / MERC: state and presence results in `R/src/`, `R/merc/`; shared `C/LOGAN_cache/blast/` | SRA run IDs and the LOGAN contig/unitig presence catalogue. Validated per-run BLAST databases are reused | Protein-level assemblies provide no supplied original nucleotide parent. Authorized same-run TBLASTN yields candidates only, with score/coverage evidence; it does not create an authoritative original mapping |

The infrastructure and subcaches below complete the cache inventory relevant to
this workflow. The source table names every provider root; the following table
explains which files supply each shared lookup or reusable sequence layer.

| Cache layer / location | What it stores and how it is used |
|:--|:--|
| Representative search inputs: `C/deepclust/extracted/deepclust_reps_blast/`; `C/deepclust_centroids_20261031/` | Existing representative BLAST volumes and retained compressed centroid FASTA parts; reconstruction receipts also remain in `C/deepclust_representatives_blast_20261031/`. The search manifest pins exact volume paths; these stores do not replace all-member Parquet retrieval |
| DeepClust reference store: `D/` | Full all-member `joined_with_index_RowGroupFinal.parquet` (`f0` accession, `f1` AA, `f2` cluster, `f3` row); `clust_index_RowGroup.parquet` and release-compatible DuckDB `persistent` index. Reuse published BLAST volumes listed in the search manifest; representative and all-member search databases are distinct |
| IMG project/source-file cache: `G/IMG_cache/cache.sqlite`, `objects/`, `catalogue/` | Project aliases, official file inventories, pinned source objects, transfer/restoration receipts and source indexes. An inventory, tape request or downloaded bundle is not itself proof of an extracted full scaffold |
| IMG metadata/mapping cache: `G/IMG_cache/metadata/img_gold_search_20261107.sqlite`; `protein_contig_mappings.sqlite` | Searchable project/environment descriptors and permanent accession/native ID/taxon/scaffold relationships with context, quality, release and evidence; reused independently of search batches |
| IMG sequence cache: `G/IMG_cache/scaffolds/sequences.sqlite`, `scaffolds/objects/` | Complete verified scaffold FASTA objects, exact taxon/scaffold identity, lengths and checksums; `scaffolds/fasta_not_found.tsv` retains dated explicit missing-file observations |
| IMG/VR indexes: `C/IMG_VR_cache/catalogue/deepclust_membership_20261107/` and `indexes/IMG_VR_2022-12-19_7/` | Protein-header membership Parquet and completion receipts; full-release nucleotide BGZF plus FAI/GZI and record metadata. Indexed viral catalogue extraction and IMG parent-context retrieval are separate joins |
| LOGAN catalogue: `L/data/catalogs/LOGAN.dir.list.txt` | Local run-presence inventory; optional live contig/unitig checks distinguish available, missing, forbidden and network-unknown. A run's presence is not a protein-to-contig mapping |
| Validated nucleotide BLAST stores: `C/LOGAN_cache/blast/<run>/`; `C/AGNOSTOS_cache/blastdb/HMP_AWS/<sample>/<source_md5>/` | Reusable complete source-assembly BLAST databases, source fingerprints, build/validation receipts and indexes. After successful construction/validation, owned raw compressed/decompressed FASTA inputs are removed; `blastdbcmd` retrieves selected full matching contigs |
| HTTP, transfer and per-search state: provider `cache/`/`http/`, `R/cache/`, per-provider `state.sqlite`, manifests and receipts | Reusable URL-response objects; exact accession/occurrence tasks; fsynced range journals for large downloads; source checksums, restored/ready states, extraction offsets, attempt logs and output checksums. They are durable artifacts; query-specific state is not a complete global accession index |

Source assets are retained once and reused across proteins and searches. Only
explicitly owned construction inputs are removed under the LOGAN/HMP retention
policy. Complete source-file presence, target-ID presence, extraction completion
and final pair export must be checked separately. Named global caches above
are independent of batches; remaining run-based caches are identified as such,
not advertised as new provider-wide databases. Private cookies/tokens are
external authentication inputs and are never part of the exported pair package.

## How protein/contig FASTA pairs are represented

A pair is an identifier relationship, not two FASTA records in the same ordinal
position. The protein is the complete AA sequence from the expanded member row.
The nucleotide partner is the complete official parent record. Shared contigs
and multiple official occurrences make the relationship many-to-many: keep one
FASTA record per unambiguous sequence identity and retain every supported link
in the mapping table. Include provider, release/version and taxon/assembly
context in keys to avoid merging unrelated records with the same short name.

The final package below specifies the output representation. Existing tools
already provide the expanded AA table, provider mapping TSVs, recovered DNA
FASTAs and original-row exports. There is currently no universal cross-provider
exporter that writes all three consolidated files in a single command. This
documentation update does not claim that such a package has already been built.

| Final artifact (illustrative filename) | Required content |
|:--|:--|
| `proteins.faa` | Complete protein sequences keyed by member accession; repeated references reuse the same sequence record; conflicting AA for one identifier is an error |
| `full_contigs.fna` | Complete retrieved nucleotide parents keyed by a unique source-aware FASTA ID; original accessions remain in the manifest. Full viral records are labeled; incomplete host context is explicit |
| `protein_contig_pairs.tsv` | Original query/HSP fields, representative/cluster key, member accession and AA, provider/native IDs, nucleotide accession and FASTA ID/path, release/taxon/assembly, full length, checksum, evidence/context kind, status and reason. Existing providers use different column names; the linked information is the common contract |
| `unresolved.tsv` and provenance receipts | Every unmapped/unavailable input and reason; partially recovered proteins retain successful links and failed occurrences. Input/configuration/source fingerprints and output checksums make each relationship traceable |

An illustrative two-protein relationship is:

```text
protein FASTA ID    nucleotide FASTA ID    relationship
P1                 source:assembly:C1    official full parent
P2                 source:assembly:C1    another protein on the same contig
P1                 source:assembly:C2    another supported official occurrence
```

This contains two protein records, two nucleotide records and three mapping
links, rather than forcing equal FASTA counts. Original HSP/expanded-row
multiplicity is retained in the row-level export as well. Generic source
`protein_to_contig.tsv` contains `protein_id`, `nucleotide_id`,
`nucleotide_length`, `fasta_path`, `source_url`, `evidence`; IMG and IMG/VR
exports preserve their additional native-ID, taxon and context fields.
`export_nucleotide_hit_rows.py` retains all original columns and can attach
full DNA inline or by FASTA path from common provider task state.

Full genomic scaffolds, transcripts, viral catalogue records, excised viral
regions and original reads are not equivalent context. Retain them with explicit
record kinds and keep similarity candidates distinct from authoritative parent
links; do not silently substitute them for an original full scaffold. No
translation, genetic-code choice or translated-CDS validation is performed by
this pairing workflow. Subsequent TBLASTN against complete nucleotide records
is a separate requested analysis, not an implicit validation step here.

# Complete installed DeepClust database: measured source counts

Census completed 2026-11-07 10:23 EST. Every row of the installed full protein Parquet was scanned, reading the f0 accession column: 19,388,011,922 rows across 116,210 row groups. This is the full installed database, independent of any BLAST query.

| Database / source label | Protein identifier rows | Share |
|---|---:|---:|
| IMG | 13,977,237,406 | 72.0922% |
| SRC | 2,012,529,592 | 10.3803% |
| MGnify | 1,874,565,078 | 9.6687% |
| NR | 427,340,415 | 2.2041% |
| Metaclust | 425,852,078 | 2.1965% |
| AGNOSTOS | 356,373,247 | 1.8381% |
| MERC | 291,254,396 | 1.5022% |
| TOPAZ | 6,997,938 | 0.0361% |
| MetaEuk | 6,232,822 | 0.0321% |
| MGV | 4,372,943 | 0.0226% |
| GPD | 3,937,486 | 0.0203% |
| NovelFams | 1,318,521 | 0.0068% |
| **Total** | **19,388,011,922** | **100%** |

These are counts of retained protein identifier rows by their source labels after DeepClust preprocessing. They are not the original publication input counts, unique amino-acid sequence counts, genome counts, or an overlap-aware census of every source that may contain a sequence. IMG provenance prefixes are grouped under IMG; all NOV-prefixed identifiers are grouped under NovelFams, and MGV-GENOME identifiers under MGV. Other source prefixes remain visible with their observed labels. No row is silently discarded. The per-source totals sum exactly to the full Parquet row count.

Counts throughout this report distinguish the full installed database, a provider release and the example search.

SMAGs was listed among the original published input sources, but no separately labeled SMAGs prefix was found in the installed accession column. This establishes absence of that retained label, not absence of SMAGs-derived sequences or Tara-derived proteins. Source labels may be lost when identical inputs are deduplicated.

# Complete A20 hash comparison and NR classification

**Validation boundary:** the digest-set counts and full DeepClust row coverage are verified. The upstream IPG digest normalization is not verified, so biological absence claims based on that reference remain conditional. Exact native-ID nucleotide mappings are also distinct from amino-acid equality and translated-CDS validation. The numbered audit near the end documents these boundaries and reconciles the counts.

Completed 2026-11-08. These are full-database sequence-hash comparisons, independent of the example BLAST search and its nucleotide-retrieval counts. The full DeepClust census above counts identifier rows; this section deduplicates normalized amino-acid sequences by SHA-256. A shared sequence can have many accessions and source labels.

## Whole-protein hashing and comparison with existing IPG20

Every sequence in the full installed DeepClust Parquet was processed, including all cluster members, rather than representatives alone. The native worker reads Arrow sequence buffers in resumable row-group chunks. Normalization converts lowercase to uppercase and removes exactly one terminal asterisk, if present. Internal stop symbols and other original ASCII residue symbols remain unchanged. Empty normalized sequences, whitespace and non-ASCII input are rejected. A20 here means the original uppercase sequence encoding: no reduced-alphabet translation and no splitting into 20-residue fragments. SHA-256 is computed over the normalized whole sequence, producing a 32-byte digest represented as 64 lowercase hexadecimal characters.

Binary digest chunks were converted to hexadecimal and externally sorted with LC_ALL=C and unique selection. Thus duplicates within and across clusters or sources count once. Comparisons use hash identity as the sequence-equivalence criterion; no pairwise alignment is involved and no separate collision audit was performed. The existing index locally labeled IPG20 was reused without rehashing its proteins. Its upstream sequence normalization and alphabet semantics are unverified; see the validation audit below. The A20 normalization just described is established for the newly hashed DeepClust sequences, not for the imported IPG digests. The A10 run was cancelled and its results removed at the user's request; no A10 counts contribute to these results.

| Measurement / set | Count |
|:--|--:|
| DeepClust protein identifier / sequence rows | 19,388,011,922 |
| DeepClust distinct A20 hashes: D | 19,094,443,692 |
| Existing IPG20 distinct hashes: I | 1,328,153,131 |
| Shared hashes: D intersect I | 540,966,890 |
| IPG20 hashes absent from DeepClust: H = I minus D | 787,186,241 |
| DeepClust hashes absent from IPG20: D minus I | 18,553,476,802 |

A streaming merge of the sorted unique DeepClust hashes and existing sorted IPG20 index measured the intersection and both set differences. The reconciliation equations are:

- DeepClust: 540,966,890 shared + 18,553,476,802 DeepClust-only = 19,094,443,692.
- IPG20: 540,966,890 shared + 787,186,241 IPG20-only = 1,328,153,131.

The exported IPG20-only input contains **787,186,241 hashes**, one sorted unique hexadecimal hash per line, gzip-compressed to **27,795,330,452 bytes**. Its uncompressed text SHA-256 is:

`12d67f26708df0311a44b5aede94241d9c72e0b934b3c890eac068baec28502c`

## NR scan scope and membership calculation

Let H be the IPG20-minus-DeepClust export above and N the hashes observed in the pinned NR BLAST database. This second comparison asks which H digests occur in this NR snapshot. Because upstream IPG normalization is unverified, the result is a verified digest comparison with a conditional interpretation as protein-sequence identity. It is not a new IPG20 export and not a protein-to-nucleotide retrieval test.

The pinned NR release is **2026-11-04T04:25:00**, comprising **182 volumes**, **1,207,322,105 sequence records** and **453,381,857,326 residues**. All 182 volume receipts completed successfully. Database metadata and 1,644 source-file fingerprints pin the source; successful restart requires compatible source, input, taxonomy and decoder identities.

For each volume, blastdbcmd streamed OID/sequence separately from OID/accession/taxid/leaf-taxid deflines. Each sequence record was hashed once with the same normalization; all associated deflines contributed taxonomy. A digest was looked up in a sorted binary input index with prefix offsets. For input matches, an atomic eight-bit mask per hash accumulated all observed classifications across accessions, sequence records and volumes. A nonzero mask means found in NR; a zero mask after every volume completed means absent from this pinned NR snapshot. Repeated occurrences do not increase the unique input count. No full extracted NR FASTA was retained.

| Input membership result | Unique hashes |
|:--|--:|
| Supplied input H | 787,186,241 |
| Found in NR: H intersect N | 713,348,078 |
| Absent from NR: H minus N | 73,838,163 |

Check: 713,348,078 + 73,838,163 = 787,186,241. An absent digest establishes non-membership in the NR hashes calculated here. Without upstream IPG normalization validation, it cannot alone establish biological protein absence or historical removal.

## Taxonomy rules

The official NCBI taxonomy dump was downloaded and validated against its published MD5. The pinned archive is **80,299,335 bytes**, Last-Modified **Sun, 08 Nov 2026 16:30:31 GMT**, with MD5 **243f370a33832c7717c7ffd57420e697**. Its SHA-256 is:

`3a71c070e0cf65e9a3b74d34e4dde6b1ae69f2a5923cd1e2a04843f56e0745f2`

Classification follows parent links in nodes.dmp, resolves historical merged taxids through merged.dmp, and validates named anchors against names.dmp. Leaf taxids are preferred when reported; otherwise the defline taxid is used. Missing, deleted-without-replacement or unresolved IDs remain Unclassified. Broad eukaryotic ancestors and generic unresolved eukaryotic placements are not forced into Protists. These requested groups mix taxonomic ranks and are operational reporting categories, rather than a single formal kingdom rank.

| Classification | Lineage rule / anchor taxid |
|:--|:--|
| Animals | Metazoa, 33208 |
| Plants | All Archaeplastida represented by Viridiplantae 33090, Rhodophyta 2763 and Glaucocystophyceae 38254 |
| Fungi | Fungi, 4751 |
| Protists | Remaining specifically classified Eukaryota, 2759, outside Animals, Plants and Fungi |
| Bacteria | Bacteria, 2 |
| Archaea | Archaea, 2157 |
| Viruses | Viruses, 10239 |
| Unclassified | Missing/unresolved taxonomy and ambiguous broad placements |

## Classification results: both sides of the NR comparison

The middle column counts unique input hashes with each category bit set. The last column counts globally unique (hash, category) pairs for NR hashes outside H. A hash present in several classifications contributes once to each applicable group; repeated accessions within the same group do not increase either column. An Unclassified occurrence may coexist with a classified occurrence of the same hash.

| Classification | Input hashes found in NR | NR outside input: hash/category pairs |
|:--|--:|--:|
| Animals | 44,626,650 | 37,228,969 |
| Plants | 22,527,219 | 15,805,964 |
| Fungi | 19,840,298 | 23,623,012 |
| Protists | 4,625,825 | 4,623,514 |
| Bacteria | 597,545,635 | 394,466,891 |
| Archaea | 18,938,372 | 9,990,934 |
| Viruses | 4,794,926 | 8,605,126 |
| Unclassified | 545,810 | 292,552 |
| **Sum of category counts (overlapping)** | **713,444,735** | **494,636,962** |

Exactly **96,493 input hashes** occurred in more than one category. Therefore the middle-column sum (713,444,735) exceeds the distinct matched-input total (713,348,078). The last-column total is a count of hash/category pairs, not a count of distinct hashes or all NR accessions. An overall distinct NR-outside-input hash count was not measured separately and must not be inferred from that sum.

“NR outside input” means N minus H. Since H already excludes DeepClust, this output may include proteins already present in DeepClust. It must not be described as NR-minus-DeepClust. Likewise, an accession's retained DeepClust source label (for example NR) differs from its sequence being found in the newer NR snapshot.

## Representative export and reproducibility

For NR hashes outside H, all defline candidates were considered. Per-volume rows were globally grouped by digest and category in DuckDB, choosing the lexicographically smallest reported protein accession; the smallest reported taxid breaks accession ties. This yields one representative per (hash, classification), including representatives for every classification when the same hash spans groups. The input-matched side intentionally exports classification counts only, without a matched-accession list.

The final **gzip-compressed plain-text TSV contains 494,636,962 data rows** plus its header, and occupies **25,035,163,665 bytes** (25.04 decimal GB). Columns are `sha256`, `category`, `protein_accession`, `taxid`. Temporary aggregation Parquet was removed after TSV conversion validated the row count.

The NR output directory is `/netmnt/vast01/cbb01/tolstoy/nr_category_comparison_20261108/`; its representative file is `NR_outside_input.representatives.tsv.gz`. The input export directory is `/netmnt/vast01/cbb01/tolstoy/deepclust_all_hashes_20261107/results/IPG20_only_not_in_DeepClust/`; its file is `reference_only.sha256.sorted.gz`.

The hash-export and NR jobs use explicit external JSON configurations, source fingerprints, completed-volume receipts and shared masks. The NR run used eight volume workers; global aggregation used 16 DuckDB threads and a configured 64-GB memory limit. Interrupted/incomplete volumes cannot establish final absence. Restart reused 177 successful volumes and replayed only five affected volumes after an explicitly validated decoder-compatible change; repeated mask updates are idempotent. Final publication verified input-count reconciliation and the representative-file fingerprint. Fixture tests cover multiple deflines, cross-category matches, merged taxids, global representative selection, restart, compressed TSV output and stop decoding.

## Encoded stop-symbol correction

The BLAST sequence formatter `%s` emitted byte 0xFF for stop symbols in five records, while FASTA formatter `%f` from the exact same pinned OIDs emitted asterisks. Replacing 0xFF with an asterisk produced an exact sequence match to the corresponding FASTA in every case. This is a serialization issue, not a missing protein. The corrected parser decodes that byte before normalizing, removes only one terminal asterisk, and preserves every internal stop. Deleting internal stops would change sequence identity and its hash.

| Accession | Encoded stop bytes | Normalized sequence length |
|:--|--:|--:|
| BEI32010.1 | 1 | 30 |
| MBN4356913.1 | 2 | 15 |
| YHA43306.1 | 8 | 101 |
| YHA43304.1 | 1 | 218 |
| YHA43302.1 | 7 | 217 |

The completed scan confirmed **5 affected records and 19 decoded stop bytes**, with no additional affected accessions. Every associated accession was retained in a per-volume audit. The consolidated evidence records the pinned-OID validation and final accession list.

Canonical calculation entry points are `hash_all_deepclust.py`, `export_reference_only_hashes.py`, `nr_category_inputs.py`, `nr_category_compare.py` and native `nr_category_scan.cpp`, under the repository's scripts/deepclust and src/deepclust directories. Exact job settings and receipts remain with the VAST outputs; all committed numerical evidence is consolidated in `data/project-evidence.json`. The PDF includes the completed results rather than transient progress snapshots.

# Project description: installation to full-contig retrieval

## Purpose and capabilities

This project provides a reusable local workflow to search DeepClust proteins, expand complete hit clusters, and retrieve the **full original nucleotide contigs containing their proteins**. It preserves original BLAST fields, amino-acid sequences, duplicate rows, one-to-many relationships and source provenance for repeated searches with different inputs.

DeepClust's published collection was constructed from approximately 22.8 billion input proteins collected in March–April 2022. The installed full sequence Parquet contains 19.388 billion retained rows. DeepClust clusters proteins; it is not a unified nucleotide assembly database. Cluster membership and protein similarity do not establish a genomic location.

The workflow supports annotation-guided cluster discovery, representative or all-member sequence searches, exact member-to-cluster lookup, full cluster extraction and source-specific nucleotide recovery. Missing nucleotide results are classified as protein-level assembly, inaccessible original assembly, absent mapping, incomplete acquisition/implementation, or restricted record scope such as viral regions and Sanger reads.

## Installation and software

The upstream package `drostlab/deepclust_dataretrieval` is pinned to commit `b406fec8460d8044697c057bcb8c34f63549d98e` under `/netmnt/vast01/cbb01/tolstoy/software/deepclust_dataretrieval/`. Its isolated environment supplies PyArrow and DuckDB **1.5.6**; upstream uses an API removed in DuckDB 2.0.

Installed launchers are `/home/tolstoy/.local/bin/deepclust-find` for annotation searches and `deepclust-extract` for indexed cluster extraction. The annotation table can locate candidate clusters by NR/UniProt names, accessions and keywords, but does not contain all member sequences. The original cluster representative is the retrieval key; an NR-linked alternate is not interchangeable.

DIAMOND **2.2.8**, `/home/tolstoy/.local/bin/diamond-blast`, was validated against BLAST databases directly. The older DIAMOND on PATH lacked this support. Direct BLAST access avoids another multi-terabyte `.dmnd` copy.

The canonical code/procedure repository is https://github.com/tolstoy-cbb/deepclust-retrieval, checked out under `/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval/`. Older running workers may still use `/home/tolstoy/LOGAN.dir/scripts/deepclust/`; their source files remain available until completion. Large databases, cache objects and outputs reside on VAST.

## Installed data and indexes

All four source tar archives were extracted and verified; their tars were deleted after validation and `.tar.verified.json` receipts retained. The all-member BLAST verification completed 6 November at 16:21 EST. The extraction root is `/netmnt/vast01/cbb01/tolstoy/deepclust/extracted/`.

| Extracted database | Verified files | Extracted size |
|:--|:--|:--|
| DeepClustParquet | 5 | 1,984.8 GiB |
| MMseqs2 cluster database | 10 | 331.6 GiB |
| Representative BLAST | 165 | 366.3 GiB |
| All-member BLAST | 2,773 | 6,103.4 GiB |

The main Parquet links accession, sequence, cluster and global row index (`f0`–`f3`). Cluster indexes record row locations and member counts, permitting extraction without a complete sequence scan. Separate standalone centroid FASTA, cluster mappings, NR accessions and annotation assets are also installed. Source-file size alone excludes unpacked/index derivatives and temporary acquisition space.

## Search, expansion and outputs

The tested search runs the **same protein FASTA against existing BLAST shards as separate jobs**, then merges results with consistent parameters and shard provenance. Representative searches reduce the search space; all-member searches cover the supplied full collection. Indexed expansion in `XPO98011_shards_20261105_201248` produced 174,543 rows / 174,305 unique members from 670 original subjects. Those are expanded members, not independent original hits.

Source-specific batches retain the entire original search row and amino-acid sequence. Outputs include full nucleotide FASTAs, protein-to-contig relations, requested/found counts and explicit unresolved reasons. Supported one-to-many links expand the relation table; FASTA records are deduplicated without dropping input rows. Exact-ID mappings may be checked against original protein translations; homologues in newer assemblies are not substituted.

Job inputs, IDs, cache/output paths, executable paths and credentials are explicit parameters. Runtime defaults and pinned release settings live in external JSON. The earlier audit covered 44 modules/entrypoints. Each provider has a skill/memo with cache structure, successes, failures and reuse instructions; credentials and large live data stay outside Git.

The provider overview reflects the **2026-11-09 19:27 EST local-state audit** and the latest completed source exports. Index eligibility is reported separately from actual sequence exports. Remote service errors retain their last-tested scope/date; a local audit does not refresh every remote file or register restoration requests. Historical validation results below remain explicitly labeled.

# Protein ID to full contig: comparison of NR, IMG and MGnify

All three workflows preserve the original protein accession and supplied amino-acid sequence as output fields. Preservation does not imply that every resolver compared the supplied sequence against the source; validation levels are specified in the audit. The goal is to resolve official source relationships, not to identify a similar protein in a newer assembly. A coding interval is used as evidence of location; the exported nucleotide record is the complete parent contig.

| Property | NCBI NR | JGI IMG/M | MGnify |
|:--|:--|:--|:--|
| Starting identity | Versioned protein accession; WP accessions can have many genomic occurrences | Native gene ID, often qualified by IMG taxon and analysis project | MGYP protein accession plus release-specific occurrence metadata |
| Official location relation | Internal NucWPLinks or public coded_by, IPG and ELink | GFF gene/protein attributes link to the scaffold in the GFF seqid column | Occurrence links protein to assembly, contig name, coordinates and pipeline version |
| Sequence retrieval | Fetch the same full nucleotide accession/version internally, then publicly if needed | Download project bundle or annotation/assembly pair; extract the full indexed scaffold | Pipeline 5.0: individual contig endpoint. Pipeline 4.1: full processed assembly, then local extraction |
| Main obstacle observed | Public suppression can hide historical links; internal retained relationships recovered them here | Legacy/project aliases, missing historical records, tape/file availability and browser authentication; efficient batch mapping is now verified | Huge metadata release, occurrence-release misses, API latency and first-time assembly transfers |
| Persistent index | Protein/nucleotide relationship evidence and versioned full-record cache | Project aliases; immutable source files; full-contig byte locations; requested protein-to-parent mappings | Protein occurrence SQLite database and per-assembly FASTA byte indexes |
| Current evidence | 1,617 proteins; 2,556 full records | 15,122 proteins with exported full contigs; source coverage incomplete | 41,343 proteins; 53,374 full contigs |

**Why NR was easier in this environment:** its exact protein-to-nucleotide relationships could be queried in batches through internal NIH/NCBI services, and sequence retrieval was independent of mapping. This recovered retained historical WP links that the public interface did not expose. That success does not guarantee equivalent coverage from public-only access, or nucleotide parents for every accession family in NR.

**Why IMG and MGnify require more work:** identifying a protein is insufficient unless the correct project/assembly and its original contig identifiers are also resolved. A project catalogue is not a gene-to-contig catalogue. Downloading a protein FASTA, or having all cluster proteins locally, does not supply their nucleotide locations. Cached source files avoid repeated transfers.

# Verified retrieval overview

The table counts expanded proteins. Sources/records can overlap: IMG/VR is a subset of IMG and must not be added to its total. GOS reads, viral regions and full host scaffolds retain distinct record kinds.

| Source | Retrieved / requested proteins | Nucleotide result and limitation |
|:--|:--|:--|
| IMG/M | 15,122 / 109,599 across verified exports | 16,347 contigs in the shared export; 15 further original-hit proteins resolved; source coverage incomplete |
| IMG/VR overlap | 8,564 exact-ID members within the IMG request | All have nucleotide records; 8,550 have full original scaffolds, 14 only viral regions |
| MGnify | 41,343 / 49,225 | 53,374 full contigs; all 56,306 mapped occurrences recovered; 7,882 occurrence-metadata misses |
| NR | 1,617 / 1,617 | 2,556 unique complete records, including suppressed WP cases |
| AGNOSTOS | 3,280 / 4,923 | All 49 GTDB failures recovered; 1,643 HMP/OSD/Malaspina proteins remain; GOS supplies reads |
| Metaclust | 1,720 / 2,318 | 1,678 records; 580 assembly mappings, 17 source mappings and one non-FASTA response error remain |
| MGV | 2,356 / 2,356 | 1,620 full viral catalogue records; host flanks are not guaranteed |
| GPD | 2,283 / 2,283 | 1,587 full viral catalogue records; host-scaffold scope is separate |
| MetaEuk | 29 / 29 | 26 full original Tara contigs |
| TOPAZ | 2 / 2 | Two original contigs, 7,854 and 3,688 nt; general resolver still incomplete |
| NovelFams | 1 / 3 | One full UHGG contig; GMGB and GEM gene-to-contig links unresolved |
| SRC | 0 officially mapped / 1,936 | Protein-level assembly has no supplied nucleotide parent; one LOGAN trial found a partial candidate |
| MERC | 0 officially mapped / 14 | Protein-level assembly has no supplied nucleotide parent; one LOGAN trial found a partial candidate; transcript context differs from genomic flanks |



The verified IMG-wide union is **22,367 proteins with nucleotide records**, of
which **22,353 have a full original scaffold** and **14 only a viral region**.
IMG/VR overlaps IMG/M and must not be added again. The authorized HMP AWS search
found candidates for 776 of 888 searched proteins, including 215 with a full-query
identical HSP; these are exploratory and do not increase AGNOSTOS official-parent
recovery. No new translation audit was performed.

# SRC and MERC: proteins assembled without a supplied nucleotide parent

The official Plass documentation states that SRC was assembled from 640 soil metagenome samples and MERC from Tara Oceans metatranscriptomes. Both were reduced at 90% identity and 90% coverage. Protein FASTA headers contain SRA identifiers. These are protein-level assemblies: the run identifier does not identify an original assembled nucleotide contig, and a numeric protein suffix must not be treated as a LOGAN contig identifier.

## SRC — Soil Reference Catalog

- Requested: **1,936 proteins from 238 SRA runs**.
- LOGAN availability checks: 205 runs have contigs and unitigs; 29 have unitigs only; 4 have neither. At least one assembly object is available for 234 runs, covering 1,926 requested proteins.
- Missing runs in that check: SRR4028118 (1 protein), SRR4029077 (6), SRR4029078 (1), SRR4029079 (2).
- Protein-to-specific-LOGAN-record mapping requires alignment; run presence alone does not establish it.

An explicitly authorized one-protein test used **SRC_SRR5574344_996606**, 578 amino acids, against same-run LOGAN contigs. It finished in **80.92 seconds**. The best candidate was **SRR5574344_23191**, a full **1,880-nt contig**, with **97.826% identity** across a 414-column alignment covering residues 165–578 (**72%** of the protein). The nucleotide alignment is on the reverse strand, coordinates 1606 to 368. There were 95 significant HSPs on 95 contigs; the highest single-HSP query coverage was 72%. No exact full-length protein match was found.

Timing: acquisition 3.82 s, source hashing 1.04 s, database build 52.85 s, validation/publication 20.35 s, TBLASTN 2.49 s, extraction/reporting 0.34 s. This is a candidate from an independent same-run assembly, not proof of an original SRC nucleotide parent.

## MERC — Marine Eukaryotic Reference Catalog

- Requested: **14 proteins from 10 SRA runs**.
- All 10 runs have LOGAN objects: 9 have contigs and unitigs; ERR1711965 has unitigs only.
- The one-protein test used **MERC_ERR1712091_495698**, 108 amino acids.
- Best candidate: **ERR1712091_314941**, a full **985-nt contig**, with **97.170% identity** over 106 of 108 query residues (**98% coverage**). Coordinates 338 to 21, reverse strand.
- Two candidate contigs were recovered. The best match is not an exact full-length match.
- Initial preparation and search took approximately 187 seconds. A repeated cached execution took approximately 4.94 seconds including command startup.

MERC derives from RNA sequencing. Recovering a corresponding transcript assembly does not by itself recover genomic flanking DNA.

## Reusable LOGAN procedure and limits

The shared script `merc_logan_tblastn.py` now accepts either SRC or MERC protein IDs, one protein per invocation. It parses the source run, reuses a validated run-specific BLAST database, or streams the downloaded compressed assembly into `makeblastdb`. After full validation, owned temporary compressed input is deleted; no complete decompressed FASTA is retained. Matching **full contigs** are extracted using `blastdbcmd`.

Cache: `/netmnt/vast01/cbb01/tolstoy/LOGAN_cache/blast/<SRA>/`.

Inputs, protein ID, cache/output paths and machine-specific paths are explicit parameters. Runtime defaults and pinned source settings reside in external JSON configuration. Only one real SRC and one real MERC run were tested; these results do not establish batch success for all runs. Unitig-only runs need a separately verified unitig retrieval/search path.

# AGNOSTOS: current recovery and original-assembly gaps

All **4,923 requested proteins** have published gene-to-contig-to-sample mappings; **3,280** have recovered nucleotide records. Counting units remain source-labelled proteins, not distinct sequences or genomes.

| AGNOSTOS source | Requested proteins | Recovered | Unresolved |
|:--|--:|--:|--:|
| Tara | 2,964 | 2,964 | 0 |
| GTDB | 183 | 183 | 0 |
| GOS | 133 | 133 | 0 |
| HMP | 1,470 | 0 | 1,470 |
| Malaspina | 92 | 0 | 92 |
| OSD | 81 | 0 | 81 |
| **Total** | **4,923** | **3,280** | **1,643** |

GOS recoveries are original Sanger reads, not assembly contigs. Tara uses original sample assembly tables and their published uncompressed MD5s. GTDB recovery repaired 35 contig-name failures (29 full contigs) through exact-version NCBI assembly reports and their declared UBA isolate prefixes, plus 14 archive-reader failures (13 full contigs). The reader had attempted seeking on streaming tar members and skipped the .fsa FASTA extension. Saved complete-record lengths and sequence SHA256 values passed; no translation or sequence matching was performed in these recoveries.

## What is cached from AGNOSTOS

The verified **4,115,594,219-byte original-data archive** contains exactly six compressed tables, with four identifier fields per row: source, sample/genome, contig and gene. It supplied all requested mappings; it contains no nucleotide FASTA. The [published release](https://doi.org/10.6084/m9.figshare.12459056.v24) has **35 files / 295,038,812,044 bytes**. Its README describes protein sequence/cluster databases, HMM profiles, annotations and contextual metadata. All 35 release files have now been downloaded, checksum-verified and inspected, with no errors or unclassified components. Retained metadata, protein headers and text indexes comprise 67 files / 120,694,445,596 bytes. No source nucleotide assemblies were found. The 34 newly downloaded raw files were removed after successful retention; the pre-existing original-data metadata archive was preserved. Therefore the full AGNOSTOS release does not replace source assembly retrieval.

Inspection also recovered **contextual_data.db (806,912 bytes)**, a searchable SQLite database with six tables for OSD, Malaspina, GOS, Tara, HMP and shared contextual fields. Its HMP table has **1,249 rows**, including all **385 requested samples**. Exactly **242** have positive IMG project IDs; the other **143** contain zero placeholders, which must not be requested as project 0. The 242 positive cases are exactly the AWS-listed subset below. The schema provides contextual/sample metadata, not a nucleotide sequence table; it is additional useful metadata beyond the six original gene-mapping files.

## HMP: archived program, available files, unresolved identifiers

The [NIH program page](https://commonfund.nih.gov/hmp) says dedicated Common Fund support ran **2007-2016**, and the program website is maintained as an archive. This does not establish a recent closure date for individual servers. Live tests found the old DRS and Aspera hosts unresolved in DNS, the hmpdcc S3 bucket returning AllAccessDisabled, and portal backends returning 403/404 despite working archive HTML. The S3 example object key was constructed from a published directory and a CFDE filename; its exact placement in that disabled bucket was not verified.

A separate, working [AWS Open Data bucket](https://registry.opendata.aws/human-microbiome-project/), **human-microbiome-project**, contains original SOAP scaffold files under HHS/HMASM/PGAs/ and HHS/HMASM/HMASM/PGAs/. Its complete listings contain files for **242 of 385 requested samples**, covering **888 of 1,470 proteins**, totaling **7,804,998,409 bytes**. Listed sizes and single-part ETags match preserved CFDE MD5s for all 242. The subsequent batch downloaded and MD5-verified all 242 assemblies, converted them into validated BLAST databases, then removed the compressed assembly inputs. The other **143 samples / 582 proteins** are absent from these scaffold inventories, not proven absent from every archive.

The first literal-identifier check used SRS011061.scaffolds.fa.bz2, whose MD5 was verified as fa5942b5669aa360c22c6cf143fde32b. Its 132,010 records use names such as **SRS011061_WUGC_scaffold_8**, whereas AGNOSTOS requests **SRS011061-118** and related identifiers. No literal requested contig IDs matched in this file. The identifier correspondence still needs to be established; no protein recoveries are added from this discovery. The preserved CFDE inventory separately lists 627 original assembly candidates and 1,706 assembly/annotation products. SOAPdenovo originals and later IDBA-UD products must remain distinct.

NCBI retains the HMP [umbrella PRJNA43021](https://www.ncbi.nlm.nih.gov/bioproject/43021), [microbial reference genomes PRJNA28331](https://www.ncbi.nlm.nih.gov/bioproject/28331), and [metagenome projects PRJNA43017](https://www.ncbi.nlm.nih.gov/bioproject/43017), including production PRJNA48479. Microbial isolate genomes, raw reads and later MAGs are different resources. For SRS011061, BioSample SAMN00032498 has sequencing-run records but the tested NCBI Datasets query returned no assembly for that BioSample; this single-sample result is not an all-HMP absence claim. Derived MAGs can use different BioSamples and do not establish original AGNOSTOS parent IDs.

The 143 samples missing from the AWS first-phase inventory all have preserved **[HMASM2 assembly entries](https://www.hmpdacc.org/hmasm2/)**: 143 files / 7,407,004,931 bytes, with file checksums and DRS IDs. HMASM2 uses IDBA-UD; it is distinct from the older SOAP collection. The advertised hmpdcc ssasm_2017 bucket prefix returns HTTP403 AllAccessDisabled, and the DRS hostname fails DNS. A bulk ENA scan using secondary_sample_accession found seven assembly records for four samples; 87 additional records were read-alignment BAMs and were excluded. Working 2025 metaSPAdes alternatives in [PRJEB103269](https://www.ebi.ac.uk/ena/browser/view/PRJEB103269) and [PRJEB103300](https://www.ebi.ac.uk/ena/browser/view/PRJEB103300) are **SRS011084 / ERZ28576781**, **SRS011115 / ERZ28577622**, **SRS017007 / ERZ28579392**, and **SRS147126 / ERZ28598373**. These four samples cover 19 of the 582 proteins. All four selected files returned readable gzip byte ranges; complete files were not downloaded or checksum-verified. They retain scaffolds of at least 500 nt and are candidate-search inputs, not verified original AGNOSTOS parents. SRS147126 is traceable through its HMP BioSample and ERR1474612 read filenames despite a different study title. No alternative assembly was found for the other 139 samples in this ENA scan. Inspection of 223 public iMicrobe project root indexes did not identify a suitable mirror; this is not a global absence claim.

Further web investigation found a [March 26, 2026 HMP support reply](https://github.com/IGS/portal_client/issues/33#issuecomment-4131271886) saying the portal was retired and access had moved to AWS CLI; [earlier support guidance](https://github.com/IGS/portal_client/issues/30#issuecomment-2576335639) warns that S3 filenames and directories differ from old HTTPS manifests. The Aspera instructions remain readable, but their host returns NXDOMAIN from local, Google and Cloudflare DNS; ascp is installed, and no authentication or transfer was attempted. An exact support-published S3 file also returns AllAccessDisabled. The error establishes disabled access, not a confirmed billing cause. CFDE preserves useful HMP metadata, but its [DRS resolver implementation](https://github.com/MaayanLab/DRC-Portals/blob/840d7f0941f416bfbca0499c6326c989cb9fcd87/drc-portals/app/ga4gh/drs/v1/objects/%5Bobject_id%5D/route.ts) proxies HMP upstream DRS links rather than establishing an independent sequence mirror. The [GutCyc collection](https://doi.org/10.6084/m9.figshare.c.3283562) has 418 records and covers only SRS011084 among the 143 missing samples. Its 254,354,721-byte ZIP is catalogued under [3478331.v1](https://doi.org/10.6084/m9.figshare.3478331.v1), but the advertised file returns404 EntityNotFound; a second GutCyc file also returns404. No archive members or claimed input/ FASTA were inspected. A third-party 2025 Filecoin preservation claim was found, but no public filename-to-content index or retrievable required assembly was verified. These leads add no sequence recoveries.

The user subsequently authorized protein similarity searches against the AWS HMP assemblies. In the first SRS011061 test, all seven supplied proteins had TBLASTN candidates across ten complete scaffolds (11,164 nt total); one protein had 100% identity over its full 166-aa query. The other best matches were partial or lower-identity alignments. Search time was 0.88 seconds; database construction and full BLAST validation took 8.67 seconds. Parameters: TBLASTN 2.17.0+, genetic code 1, E-value 1e-5, SEG enabled, up to ten subjects per query and eight threads. These are exploratory candidates, not authoritative original-parent recoveries, and do not increase the identifier-based recovery totals. The validated BLAST database is retained; its compressed source was removed, and no decompressed full assembly FASTA was written. Full matching scaffolds are extracted with blastdbcmd. The all-sample batch completed in 912 seconds: 888 proteins / 242 sample assemblies searched, 776 proteins with candidates, 112 without qualifying hits, and no failed jobs. Of the 776, 215 have at least one full-query 100%-identity HSP; this requires qstart=1, qend=qlen and alignment length=qlen, rather than rounded coverage. All 1,653 distinct sample-scoped full contig records (12,140,502 nt) were extracted and their lengths checked against BLAST. The database cache totals 10,833,315,568 bytes, with no compressed source assemblies remaining. Another 582 proteins in 143 samples lack a file in the checked AWS scaffold inventories. AGNOSTOS describes 1,249 HMP metagenomes, whereas the AWS assembly README describes 690 quality-control-passing samples from the first sequencing phase; absence from that AWS collection does not mean that a sample was never assembled. The omission reason for each missing sample remains to be established.

## Authorized HMP-to-LOGAN trial

The user authorized an exploratory SRS-to-run-to-LOGAN protein search, separate from identifier-based original-parent recovery. Two proteins were selected: SRS011084-1715 / 601 aa and SRS011115-8398 / 139 aa. Each sample maps through ENA to four single-sample WGS runs; all eight lack LOGAN contig and unitig objects. Expanded checks across **six samples / 16 runs** found no contig objects. Fifteen runs also lacked unitigs; SRR8391862 returned HTTP200 for a **55-byte compressed unitig object that decompresses to zero bytes**. A known-positive LOGAN control was reachable. Therefore **no TBLASTN search was launched**, and there are no alignment/timing results to report. This is a preflight data-availability failure, not a failed protein match or a global HMP/LOGAN census. The generic driver now accepts an explicitly documented --sra-accession while preserving the original protein ID and DB-only cache reuse.

## OSD and Malaspina: resources remain reachable

**OSD: 81 proteins / 43 samples.** The [current data portal](https://data.ocean-sampling-day.org/) and its OSD2014 metadata page return HTTP200; VLIZ preserves contextual metadata and ENA identifiers. [ENA PRJEB8682](https://www.ebi.ac.uk/ena/browser/view/PRJEB8682) currently lists **467 sequencing runs: 150 WGS and 317 amplicon**. Its tested ENA analysis-file inventory returned no rows. The [official legacy assembly guide](https://github.com/MicroB3-IS/osd-analysis/wiki/OSD-assemblies) specifies individual SPAdes assemblies, but its mb3is.megx.net host fails DNS. Tested alternate MPI paths return 404. Metadata/raw-read availability does not establish access to those original contigs.

**Malaspina: 92 proteins / 33 samples.** The [companion data site](https://malaspina-public.gitlab.io/malaspina-deep-ocean-microbiome/page/data/) and [BioStudies S-BSST457](https://www.ebi.ac.uk/biostudies/studies/S-BSST457) API return HTTP200; the latter advertises 14 files including gene collections and 317 MAGs. ENA PRJEB40454 lists two analysis records, including the 58-sample deep-ocean coassembly; PRJEB52452 lists 152 analysis records for the [newer vertical-profile collection](https://pmc.ncbi.nlm.nih.gov/articles/PMC10834958/), with **24 of our 33 sample labels** represented. These record counts are not unique genome or sample counts. AGNOSTOS used the older **116-sample RAY-Meta assemblies**; the later MEGAHIT assemblies/coassemblies are not interchangeable original parents. No original ICM/MP contig crosswalk has yet been established.

Both have live data resources; their unresolved problem is the specific original assembly release and identifier relationship. Next investigate an OSD original-assembly mirror and the original Malaspina RAY-Meta assets. Keep exploratory similarity candidates separate from verified original parents. Evidence, inputs and completion receipts are consolidated in data/project-evidence.json under the AGNOSTOS recovery, release-component, HMP stewardship/LOGAN and OSD/Malaspina records. Persistent cache: /netmnt/vast01/cbb01/tolstoy/AGNOSTOS_cache/.

# Metaclust: several identifier systems, several retrieval routes

The 2,318 requested proteins comprise 1,067 embedded nucleotide accession cases, 588 legacy JGI cases, 530 OM-RGC cases, 112 UniParc cases and 21 other source IDs.

- **Direct nucleotide accessions:** retrieve complete versioned records. Arbitrary numeric identifiers and UniParc UPI IDs must not be sent to nuccore as nucleotide accessions.
- **UniParc:** retrieve official cross-references, validate the supplied amino-acid sequence, then follow GenBank `coded_by`, IPG, or verified BV-BRC mappings. The recorded passes resolved 70 proteins through GenBank/IPG and 25 more through BV-BRC, leaving 17 UPI cases unresolved. Some archived accessions have no current mapping.
- **Legacy JGI:** exact original assembly filenames matter. The audit found 175 unambiguous files across 178 projects, totaling about 121.05 GB. Many required tape restoration. One old portal redirected to the wrong project; an exact filename search recovered the correct source for 198 proteins. Another source has two different-content files with the same original filename and remains ambiguous.
- **OM-RGC/Tara:** the original 8.346-GB crosswalk was acquired and indexed with 40,154,822 exact ID links. Join OM-RGC to original Tara GeneID, then to the exact full contig in the sample assembly table. The gene nucleotide column is not a full-contig substitute. Not every requested ID was resolved by the initial mapping pass.

The recorded outcome is 1,720 proteins / 1,678 records, with 580 assembly/contig mappings, 17 source mappings and one error unresolved. These are workflow outcomes, not proof of absent DNA. Previously recovered contigs remain cached, including 206 JGI-derived proteins retained through the earlier cleanup. The Metaclust JGI bridge has its own plan/request ledger; main IMG queue activity alone does not establish its progress. Record kind distinguishes genomic DNA from transcripts.

Cache: `/netmnt/vast01/cbb01/tolstoy/Metaclust_cache/`. JGI sources reuse the persistent full-project IMG cache; already cached Tara metadata/assets are reused across sources. Historical whole-project JGI file inventories are provenance records, not current downloads.

# MGnify: completed acquisition and remaining mapping gaps

The original acquisition queue finished with **41,316 retrieved proteins and 53,328 full contigs**, **27** cases then labeled as requiring an unresolved processed-assembly route, and **7,882** proteins absent from the selected occurrence table. The November 9 targeted recovery increased coverage to **41,343 proteins, 53,374 full contigs and 56,306 official occurrence links**. All occurrence-mapped inputs now have their listed occurrences recovered; the 7,882 occurrence-release misses remain unresolved. This is not complete nucleotide coverage of all 49,225 inputs.

## Complete metadata scan and what a miss establishes

The **2026_07 occurrence Parquet, 546,647,111,537 bytes**, is cached. The completed scan covered all **69,564 row groups**, finding 41,343 requested proteins and not finding 7,882. The official occurrence relation is MGYP protein -> study/assembly -> exact contig name, complete contig length, gene coordinates, strand and pipeline version. Several occurrences may belong to one protein, and several requested proteins may share a contig.

A subsequent exact-ID check found **all 7,882 accessions absent from the 2026_07 all-protein sequence Parquet as well as its occurrence metadata**. Ten known-present controls were all recovered. The check read every candidate ID-column chunk selected from the complete footer: **10,817 row groups, 5,327,013,301 compressed column bytes, about 344 seconds for the ID scan after footer acquisition** including controls. It did not download the 1.1 TB sequence file or infer absence from representative-API 404s. Source validators, footer and range hashes, completion receipts and per-accession results are retained.

The input proteins contain only standard amino acids, with lengths 21–878 aa and a median of 200 aa. This excludes an obvious malformed-sequence explanation for the set, though the membership test itself uses IDs rather than sequences. Absence under the original accessions in the current release does not prove that no identical sequence has another ID, that original DNA is unavailable, or that every accession was formally suppressed.

Historical evidence identifies at least one real source gap: **MGYP000025871056** appears in the official 2022 FASTA with a 452-aa sequence exactly equal to the supplied DeepClust sequence, but its header lacks the FL field. The [2022 release README](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2022_05/README.txt) explicitly acknowledges a subset without FL, biome or ERZ metadata. This explains that example's historical metadata status; it is not a demonstrated cause for all 7,882. A prefix of one 2022 occurrence file was also examined, but no whole-release absence claim is made from that prefix. The complete **2019_05 MGYP-to-assembly table** was cached and checked against the publisher's MD5, then all **1,106,951,200 rows** were scanned. It recovered **2,176 input proteins linked by 2,444 distinct protein/assembly relationships to 1,467 assemblies**; **5,706 inputs were not found in that historical table**. A separate known source row served as a positive control and is excluded from these input counts. The gzip scan took about 195 seconds after archive acquisition. Comma-separated assembly lists were expanded explicitly for this release, preserving every original parent; newer releases use a different delimiter.

For the example above, the 2019 table identifies **ERZ650754**. Thus an original assembly relationship survives even though the protein lacks metadata in the checked 2022 record and is absent under its original accession from the current catalogue. Cached listings identify **942 indexed processed assemblies** that are parents of **1,271** of the 2,176 recovered IDs. These are positive cache observations, not an exhaustive negative cache census. All four original 2019_05 header archives are now checksum-verified and fully scanned across 1,106,951,200 rows. Their exact matches cover the same 2,176 missing inputs, plus one excluded positive control. Header indexing, exact source-contig resolution and a completed production export remain separate steps. The earlier five-protein method preview is not added to production totals. Ordinary recovery performs no translation unless explicitly requested. Archive and scan receipts are fingerprinted in the consolidated evidence.

No official retirement/alias history was established for all 7,882. The next unresolved steps are to integrate the recovered historical headers with exact source contigs and, for the 5,706 without a 2019 assembly/header link, inspect later historical inventories or obtain a provider crosswalk. Full per-accession findings, controls, input/output fingerprints and validation scope are consolidated under `mgnify_metadata_miss_investigation_20261109` in the evidence file.

The [MGnify Proteins API documentation](https://docs.mgnify.org/src/docs/mgnify-proteins-api.html) states that detailed API records are restricted to cluster representatives. Therefore a non-representative's portal/API 404 cannot decide whether its protein sequence exists or whether an occurrence can be recovered. A redirect to a different representative also does not authorize substituting that representative's nucleotide location for the input protein.

## Pipeline-specific acquisition and caching

Pipeline version comes from Parquet `pipeline_version` and the analysis API's `pipeline-version`, not from accession shape or collection date. Float values such as 4.099999904632568 represent 4.1. MGYA00241967 is a 4.1 example; ERZ773202 has separate 5.0 and 4.1 analyses, and the resolver selects the occurrence-compatible analysis.

- **5.0:** use the analysis-specific single full-contig endpoint, validating the exact ID, full length and coordinate bounds.
- **4.1:** obtain the complete processed-contig FASTA for the analysis, build its local byte-offset index, and extract the required full contig. This is a metagenome assembly, not necessarily an organism's complete genome. Cache it once for later proteins and searches.

Mapped occurrences comprise **17,558 links across 5,579 distinct 4.1 assemblies** and **38,748 across 8,167 distinct 5.0 assemblies**. These are mapping-inventory counts, not downloaded-file counts or per-version performance measurements. An uncached 4.1 assembly usually costs more to acquire than one 5.0 contig; a cached 4.1 extraction can be faster than a fresh remote 5.0 request.

Four retrieval workers use separate HTTP sessions, pacing and shared download/build locks. Task updates and publication remain coordinated so one assembly is not downloaded or indexed repeatedly. Initial metadata acquisition was large, and serial first-time 4.1 transfers previously blocked later proteins; those bottlenecks do not imply missing source DNA.

## Recovered request errors and remaining outcomes

All eight previously reported request errors were retried successfully, recovering **10 full contigs**: eight records through 5.0 and two through 4.1. These are included in the totals above. The old worker exhausted transient retries without preserving the exact HTTP status in its final exception; a specific original status cannot now be asserted. The canonical client preserves typed HTTP failures and attempts alternative official occurrences. Selective recovery preserves successful rows and does not reset unrelated tasks.

Keep four outcomes separate: a missing occurrence entry; a mapped protein whose processed assembly remains unresolved; a transport failure; and a record that fails identity/version/length validation. The November 9 audit found that the old processed-assembly label concealed 23 read timeouts, three truncated response bodies and one assembly with no compatible analysis. It also found 20 missing additional occurrences on 18 proteins marked downloaded. These were transport and completeness defects, not evidence of biological sequence absence. The corrected resolver preserves partial outcomes; streamed-body retries and selected-state recovery are covered by regression fixtures.

The targeted repair recovered all 27 previously unresolved proteins and 20 additional occurrences on 18 previously completed proteins: **47 links and 46 new distinct contigs**. Twenty-three of the 27 initially failed records were already present in indexed assembly caches. Two exact-version ENA parent records provided fallback routes, including a missing-analysis case and a repeatedly truncated MGnify assembly download. ENA returned original full contigs of 11,426 and 2,010 nt. These are authoritative accession relationships, not amino-acid translation validation.

The final occurrence audit compares assembly, exact contig name, coordinates and normalized strand for every requested protein. Expected and stored distinct keys both equal **56,306**, with **zero missing or extra keys**. Exported full-contig lengths and sequence SHA256 values are checked against saved state. **1,141 historical links lack a saved pipeline-version field**; the audit reports this provenance gap rather than filling it by assumption. The new bulk resolver records the pinned version and selects a compatible analysis, or documents an exact ENA fallback. None of these checks establishes amino-acid translation agreement for every recovered protein.

Cache: `/netmnt/vast01/cbb01/tolstoy/MGnify_cache/`. The requested occurrence subset is `occurrences.2026_07.sqlite`; processed assemblies and byte-offset indexes are reusable. The complete Parquet is metadata, not nucleotide sequence. Detailed recovery evidence, configuration and output fingerprints are in the consolidated evidence file (`mgnify_complete_occurrence_recovery_20261109`, alongside historical `mgnify_error_recovery` and `mgnify_recovered_links`). Final audit code is pinned at commit `f8f8103`; the manifest distinguishes that audit from earlier working-tree recovery stages.

# IMG and IMG/VR: batch mapping and full-contig retrieval

## IMG/M identifiers

IMG retrieval starts from the native gene ID. Metagenome identifiers normally also require the **IMG taxon ID** and an unambiguous source project. A GOLD analysis label (`Ga...`), IMG taxon (`330...`), JGI analysis project and Data Portal file ID are different identifiers. A gene suffix must not be truncated or guessed to manufacture a scaffold ID.

The current online batch table supplies the exact protein-to-scaffold relationship. Compatible cached GFF/FNA pairs can also supply that official relationship for requested IDs, without indexing unrelated genes. Exact scaffold headers locate the complete nucleotide record. Gene DNA/CDS-window exports are not full contigs.

## Primary IMG/M method: batch protein-to-scaffold mapping

The current reusable mapper is **`map_img_requested_proteins.py`**, using
`mapping_method=expanded_table`, **50 proteins per batch and three concurrent
batches**. It maps only the supplied known-taxon protein list, reuses permanent
relationships and records unmappable proteins separately. It changes neither
Gene Cart nor Scaffold Cart and does not fetch nucleotide sequences. The earlier
individual-page method is described in the appendix, not the main procedure.

### The two-request sequence

**Request 1: build the expanded table.** Send a read-only request to
`https://img.jgi.doe.gov/cgi-bin/mer/main.cgi` with these query fields, repeating
the URL-encoded `gene_oid` value for every protein in the batch:

```text
section=MetaGeneTable
page=showExpandGeneTable
expand_gene_table=inc_gene_scaf
gene_oid=TAXON assembled NATIVE_PROTEIN_ID_1
gene_oid=TAXON assembled NATIVE_PROTEIN_ID_2
```

**Request 2: retrieve the mapping rows as JSON.** Extract the returned HTML
page's actual YUI `DataSource` URL and `initialRequest`, then GET the generated
**`json_proxy.cgi`** table and follow pagination through `totalRecords`. Read
**GeneID, TaxonID, Assembled, Scaffold, ScaffoldLength and ScaffoldDisp**. This
avoids one complete protein-detail page per target. Dynamic table session/cache
parameters remain private and must not be hardcoded.

Validate exact requested identities, matching taxon, assembled type, positive
full length and a same-origin link identifying the scaffold. Preserve supported
one-to-many links; do not derive parent IDs from protein suffixes. The result is
an official identifier relationship, not a new amino-acid/translation validation
or a census of every historical occurrence. No full-project gene index is built.

### Run, resume and inspect results

Input is a headered TSV with **protein, native and taxon**, one row per unique
protein; additional input columns are retained. Keep original duplicate BLAST
rows separately for the later relationship join. The complete [external configuration example](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/config/img-batch-mapping.example.json)
sets paths, browser cookies, source controls, cache, retry delays and concurrency.
The [current procedure](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/img-scaffold-retrieval.md)
contains the launch command and a short read-only request example.

```bash
nohup /absolute/repository/.venv/bin/python \
  /absolute/repository/scripts/deepclust/map_img_requested_proteins.py \
  --config /absolute/job.json \
  > /absolute/job/worker.log 2>&1 < /dev/null &
```

Resume with `--resume`. The input fingerprint and non-runtime configuration must
agree; batch size, worker count and mapping method can change with recorded
resume provenance. Each thread has its own authenticated HTTP session and cache
connection. Browser cookies are separate from Data Portal bearer tokens; there
is no fixed session lifetime established. Renewed jars require new worker
sessions, then checkpoint resume.

Verified relationships are committed to the common permanent cache before
progress advances. In this deployment it is
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/protein_contig_mappings.sqlite`.
Batch JSONL files are audit exports. Later BLAST inputs reuse the common cache.

**Skip and report an unmappable protein, then continue.** The explicit
`unmapped_output` TSV preserves input columns plus reason, detail, source and
checked_at. It is atomically published, deduplicated by protein and replay-safe.
Status distinguishes processed, mapped and unmapped proteins; processed equals
mapped plus unmapped. Missing scaffold fields do not by themselves prove gene
deletion. Authentication failures, exhausted transport retries, malformed tables
and persistence failures stop with checkpoints rather than fabricating misses.

### Measured evidence and limits

| Live test | Proteins | Distinct datasets | Total seconds | Exact mapping/full-length agreement |
|---|---:|---:|---:|---:|
| One batch | 24 | Not tabulated | 13.031 | 24/24 |
| One batch | 50 | 15 | 8.746 | 50/50 |
| Three concurrent batches of 50 | 150 | 44 | 13.044 | 150/150 |

The production pass applies this method to **73,420 supplied known-taxon
proteins**. These settings are measured operating choices, not established IMG
limits or a promised throughput. The rows above are separate small tests, not a
controlled speedup estimate. The earlier individual pass observed roughly
30 seconds per 24-protein window; provider and dataset latency vary.

Historical public source at IMG-ProPortal commit
`a913052644cfffa5ddc8ec93d6ce1b65e65e4040` revealed the route. It describes
`main.cgi` launching `main.pl`, with grouped metadata helpers behind
`MetaGeneTable`. Old SQLite/ZIP paths are internal server files, not demonstrated
public downloads; the 2018 code does not establish today's server architecture.
The batch web action was verified live independently. This is a working website
interface, not a guaranteed public REST API.

Evidence records: `IMG_core_batch_mapping_probe_20261110`,
`IMG_production_batch_mapping_upgrade_20261110`,
`IMG_parallel_3x50_mapping_20261110` and `IMG_skip_unmappable_policy_20261110`.
They retain test agreement, timing, input/checkpoint/configuration receipts and
relevant fixture checks. Current progress remains in the job status file.

### Mapping is followed by full-contig retrieval

The direct-export queue completed on **2026-11-11 at 15:12 EST**: all
**49,404 queued scaffolds** were recovered, totaling **42,271,733 nt**, with
**zero new unavailable records**. Together with 22,656 previously cached
scaffolds, the original 72,081-scaffold request now has **72,060 positive
recoveries (99.97%)** and **21 previously reported missing-FASTA outcomes**.
The merged queue FASTA was independently rechecked for its SHA-256, exact unique
IDs, official full lengths and valid nucleotides; all 72,060 positive ID/length
keys are present in the shared sequence catalogue. Older baseline objects were
not all rehashed in this completion audit. This is a scaffold-cache result;
provider-wide protein counts have not been recomputed through a new joined
export. Evidence: `IMG_direct10x3_completed_20261111`.

A subsequent selective-failure diagnosis repeated exports for all 21 remaining
records and four successful controls from the same three projects: all 21 still
returned missing FASTA; all four controls returned valid full DNA. Detail pages
checked for one missing and one successful example per project retained their
IDs, original scaffold names, lengths and gene counts. The independent DNA
viewer returned empty sequences for the three missing examples and complete
matching DNA for controls. This establishes a selective IMG metadata/sequence
retrieval inconsistency, not the exact underlying file/index failure. The pinned
IMG/VR catalogue contains none of those 21 exact original-scaffold keys. Current
Data Portal inventories list three original assembled nucleotide FASTAs RESTORED
(total 2,210,567,051 bytes); their transfer access and target-record contents
remain unverified. No full assemblies were downloaded or restoration requested.
Inventories/aliases are now retained in the common project cache. The shared IMG
sequence cache contains 76,979 distinct taxon/scaffold keys: 72,060 from this
request and 4,919 additional records. Evidence:
`IMG_missing_fasta_diagnosis_20261111`.

After mapping, deduplicate exact parent records with taxon, full length and
compatible source identity retained. Reuse checked full records from project
files, existing exports and the common sequence cache
(`IMG_cache/scaffolds/sequences.sqlite`, `scaffolds/objects/`) before requesting
missing DNA. Mapping success is separate from downloaded-contig success.
`run_img_mapped_downloads.py` and `download_img_scaffolds.py` export a frozen
selection directly, ten full scaffolds per HTTP request and three in parallel.
The cart-loading and cleanup implementation has been removed.
The 25,000-ID cart capacity and ten-scaffold immediate export limit apply to
DNA export, not to this batch mapping request. Three concurrent exports were
verified in the completed **5,000-scaffold / 11,895,880-nt** run. Records and
checksums are durable before authorized cart cleanup. No CDS slicing or
translation is part of this retrieval.

The November 10 cart controller used **5,000-ID
cart batches**. It fills and verifies a cart, downloads/cache-checks complete
scaffolds, verifies removal after successful DNA retrieval, then fills the next
cart. The earlier large cart was cleared under explicit authorization, with
zero confirmed twice and an actual empty Scaffold Cart page verified before
reloading. Cart contents are not sequence-cache contents: resetting a cart
preserves all verified DNA. The November 10 restart baseline contained **2,257** requested
scaffolds, leaving **69,824**: thirteen 5,000-ID batches plus 4,824 IDs. Runtime
configuration is external; provider capacity does not override the user's
5,000-ID operating limit.

The loader previously submitted 100-ID files, requiring 50 uploads per full
cart. On November 11 the user requested a single 5,000-ID upload file; the
external upload-size configuration was changed accordingly. A live full-file
submission returned truncated Loading HTML after 64.88 seconds, with 2,900
entries still verified immediately afterward. This is an unconfirmed upload,
not a completed 5,000-ID load. Exact membership is reconciled before retries.
Evidence: `IMG_bulk_file_upload_20261111`.

At 12:10 EST the fifth cart stopped after cart-page reads exhausted the
90-second deadline and configured retries. Four carts had completed: 19,979
new full scaffolds and 21 explicit unavailable outcomes, plus 2,257 previously
cached scaffolds (22,236 positive recoveries). The user then reduced the target
to **1,000 scaffolds per cart**, uploaded as one file. A replacement frozen job
retains the original 72,081-ID scope through 72,060 input records plus the 21
previously reported gaps. Its transition verifies and clears only the old known
cart before launching the new controller; local DNA is preserved and reused.
The old-cart reconciliation uses an external 600-second deadline to allow its
large page to finish. Evidence: `IMG_cart1000_transition_20261111`.

The transition verified all 5,000 prior entries, cleared that cart, and launched
the 1,000-cart controller. At 12:27 EST the user explicitly switched to **direct
exports: ten full scaffolds per HTTP request, three requests in parallel**.
The cart controller was stopped and the mapped-download runner launched with
72,060 requested records, reusing the common cache. It does not read or mutate
the browser cart. Its 1,000-record batches are local checkpoints only. The live
cart form sends selected IDs as repeated `scaffold_oid` parameters to the same
full-scaffold export action; direct requests avoid loading its statistics page
before every export. The previous 21 unavailable outcomes remain reported
separately. Evidence: `IMG_direct10x3_20261111`.

At the user’s request, obsolete cart entrypoints and mutation paths were
removed from the repository. Direct exports, full-record validation, mapping
table pagination, cache persistence, missing-file reporting and bounded retries
remain. The running job was isolated during cleanup and then resumed with the
cleaned code and unchanged frozen inputs/configuration. **89 IMG tests passed**
including three independent export sessions, resume/cache reuse, mixed valid
DNA and missing-file replies, manifest tamper rejection, request limits and
real stalled-HTTP deadlines. Evidence: `IMG_cart_code_removal_20261111`.

Direct-download timing: one uninterrupted 1,000-scaffold checkpoint completed
in **181.44 seconds** (about **331 scaffolds/minute; 19,841/hour**), including
HTTP export, isolated-worker startup, nucleotide validation and shared-cache
publication. A subsequent active interval produced about 316 scaffolds/minute.
These are end-to-end recoveries, not just HTTP responses. The early samples
therefore support roughly **320–330 scaffolds/minute** at three parallel
ten-scaffold requests; remaining-download ETA is conditional on this rate and
provider availability. Raw timings, counting scope and timestamped estimates
are in the same evidence record.

A paired one-scaffold format probe found no improvement from the historical
`exportFasta_noHeader` action: both variants returned the same HTML-wrapped
2,578-nt FASTA, with 36,446 response bytes and times of 1.819/1.818 seconds.
This is a single paired test, not a general throughput benchmark. Production
requests were unchanged. A later explicit cart-cleanup request removed the
remaining 1,000 entries and verified zero; direct exports and the local cache
were unaffected. IMG documents Workspace scaffold-set exports and computational
jobs for large FASTA exports; this alternative has not been tested for the
current input. Evidence: `IMG_plain_fasta_probe_and_cart_clear_20261111`.

Tracing pinned 2018 source found that the export handler calls
`MetaUtil::getScaffoldFna`: a taxon/scaffold partition lookup selects a local
SQLite file and retrieves `scaffold_oid, fna` from `scaffold_fna` by ID, with
a ZIP-member fallback. These are internal storage reads, not another HTTP API;
current storage architecture and public access to those files are unverified.
The alternate `MetaScaffoldGraph/metaScaffoldDna` display was tested on the same
2,578-nt scaffold and returned identical DNA in an HTML textarea, in 4.141 and
4.116 seconds. It demonstrated no faster bulk route. The old whole-taxon FASTA
dispatch is disabled, while a bulk gene helper slices CDS sequences and cannot
replace full-contig retrieval. Production settings stayed unchanged. Detailed
call-chain/source hashes: `IMG_export_backend_source_trace_20261111`; source
links and request parameters are in the scaffold retrieval guide.

A **Scaffold Search History Cart** reports saved-search history lines, not
scaffold entries. Use Scaffold Cart membership or the Workspace Scaffold Sets
home page's explicit scaffold count. Statistics, depth and lineage retrieval
messages describe cart rendering, not DNA downloads. Long-rendering pages can
show old header counts. A JavaScript redirect to JGI OpenID is now classified as
expired browser authentication. Requests have total deadlines and bounded
retries; HTTP 200 alone proves neither a successful export nor cart removal.

A direct full-scaffold export diagnostic retrieved ten exact records (12,027 nt).
The mapped-ID trial had **550 verified contigs**, including those ten, before
it was stopped to return to the user's cart workflow. All remain in the common
cache. The optional runner and external configuration are preserved; it checks
a fingerprinted official mapping manifest and every full-length FASTA without
reading/changing a cart. It became the active workflow again on November 11 as described above. JGI documents
Globus for staged Data Portal files; no documented arbitrary Scaffold Cart-to-
Globus route was found. Evidence: `IMG_cart5000_restart_20261110` and
`IMG_direct_scaffold_export_20261110`.

On November 11, an authenticated retry established that some exports contain
the literal **“Fasta file not found.”** under exact requested scaffold headers.
A diagnostic ten-record response contained six such messages and four valid
full scaffolds, including a valid record in the same taxon as missing records.
This is a source-record availability gap; it does not prove that the entire
project is unavailable. The authorized policy now lists and skips these exact
responses, retains valid DNA from mixed replies, and continues. Unexpected data,
authentication errors and exhausted network failures still checkpoint and stop.

The persistent list is `IMG_cache/scaffolds/fasta_not_found.tsv`, with taxon,
scaffold, expected length, reason, provider message, source and observation time.
Reports are durable before checkpoint advancement and cart cleanup. Positive
DNA and reported gaps are disjoint and must account for the complete request;
missing records are never counted as recovered contigs or inserted into FASTA.
A later job can recheck these dated source gaps. The second 5,000-ID cart
completed with **4,979 verified full contigs and 21 reported missing records**,
was cleared, and the next cart began loading. Together with the 2,257-record
restart baseline and the first 5,000-record cart, this gives **12,236 verified
requested full scaffolds** at that checkpoint. Evidence:
`IMG_missing_fasta_skip_continue_20261111`.

The saved official mapping includes full scaffold length before DNA download.
Across the 72,081 distinct taxon/scaffold pairs, the median is **536 bp**,
interquartile range **361–936 bp**, 99th percentile **3,705 bp**, and full range
**150–1,200,893 bp**; total length is **63,629,320 nt**. Each scaffold is counted
once, regardless of the number of mapped proteins. The
[length-distribution PNG](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/figures/IMG_mapped_scaffold_lengths.png)
uses 60 equal-width bins in log(length) and logarithmic axes as requested. The
full length range is retained, including the sparse long-scaffold tail. `plot_img_scaffold_lengths.py` and its external configuration
preserve the calculation; complete bin counts and fingerprints are under
`IMG_mapped_scaffold_length_distribution_20261110` in the project evidence JSON.
This includes pending DNA records; mapping lengths do not establish retrieval.

## What the Data Portal Elasticsearch index contains

JGI Data Portal searches **file descriptors**, not GFF/FASTA contents. A file document includes its file ID, name, size, checksum, readiness, IMG taxon and analysis-project metadata. API results group files under `organisms[]`, often using JGI analysis-project groups. Search may return other files from the same group, so project/version and file-role matching must still be verified locally.

This index is useful for identifying exact project bundles or GFF/nucleotide files, estimating transfer size, and finding whether each file is on disk or tape. It does not supply a universal protein-to-scaffold lookup. Project/GOLD metadata and file inventory alone do not establish the requested protein-to-scaffold relationship. Dataset pagination, exact taxon/project filters and result limits must be handled before interpreting a missing file as absent.

## Permanent shared protein-to-contig mapping cache

The authoritative mapping database is
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/protein_contig_mappings.sqlite`.
It is common provider data, independent of a BLAST batch directory. Batch JSONL
and TSV files remain exports and execution evidence. They are never the sole
copy of a newly verified relationship.

The initial migration imported **all resolved rows found in 29 existing IMG/M
and IMG/VR mapping files**. After deduplication it contained **26,681 proteins
with verified relationships** plus **632 candidate-only proteins**. The importer
retains original row fields, source-file fingerprints, provider, native ID,
taxon, parent record, length, source/version, record kind and evidence quality.
Identical content is deduplicated without using a batch ID as a key. Multiple
parents, source versions and protein aliases are retained. Historical viral
regions remain distinguishable from subsequently recovered original scaffolds;
these record counts must not be read as the current unresolved-host count.

An audit of the paused run's first **4,908 processed proteins** found **4,792**
already represented by preserved exports and **116** whose relationship had
been discarded by the old cache/deduplication branch. All 116 were subsequently
recovered into this common database before the main cart workflow continued.
The cache is populated from resolved exports and requested-protein lookups.

The online resolver now checks the common database before contacting IMG. It
commits every verified result **before checking whether its contig is cached or
already selected**, and before returning a parallel lookup result. A successful
request is therefore retained even if another request in the same window fails.
This applies to aliases, cached-contig matches and proteins sharing a scaffold.
A complete official detail response can be reused as a complete relationship
set. One consistent imported verified IMG parent is reusable as known evidence,
without claiming that the old export captured every official occurrence.
Ambiguous/multiple versioned parents require a fresh official lookup. Legacy
candidates remain labelled and are excluded from verified IMG cache reuse.

Jobs explicitly supply `mapping_cache` and `mapping_cache_timeout_seconds` in
their external configuration. The importer is `img_mapping_cache.py --config
/absolute/import.json`. It records per-source checksums and import counts;
source exports are not required to remain present for later relationship
queries. The database's `relationships` table retains normalized searchable
columns and the original evidence JSON; `complete_lookups` retains complete
official response sets, and `imports` records migration provenance.

Example independent lookup by protein accession:

```bash
sqlite3 -readonly -header -separator $'\t' \
  /netmnt/vast01/gp/home/tolstoy/IMG_cache/protein_contig_mappings.sqlite <<'SQL'
SELECT DISTINCT provider, protein, native, taxon, contig,
       length, kind, release, quality
FROM relationships
WHERE protein = 'Environmental_JGI_Aquatic_Ga0209293_100000221';
SQL
```

The registry contains mappings, not a claim that every referenced nucleotide
asset is currently downloaded. Verified full-contig availability is checked
separately. Migration/recovery receipts and validation results are consolidated
under `IMG_permanent_mapping_cache_20261110`. Fixtures cover cross-job reuse
without an HTTP call, aliases and multiple parents, conflict protection,
idempotent source imports, and preserving a successful mapping when another
parallel request fails.

## Cached source files and full contigs

The persistent cache at `/netmnt/vast01/gp/home/tolstoy/IMG_cache/` retains project
aliases, file inventories, source versions, complete downloaded files, provider
checksums and full-contig byte locations. Downloaded source files, retrieval
mappings and exported nucleotide records are separate checkpoints. A source-file
presence check does not establish that a requested protein has been recovered.

The frozen November 9 original-IMG export snapshot contains full contigs for **137/156
proteins**, leaving **19** without exported full contigs. One requires project-file restoration (Ga0499911), and eighteen need further
source/project resolution checks. These are original hit
subjects, not expanded cluster-member counts. The latest requested-ID batch recovered all **11/11 proteins** as **11 full source
contig records (8,749 nt total)** in **264.981 seconds (4 min 25 s)**. It matched
only the supplied protein IDs in cached annotations and extracted entire FASTA
records. All original hit columns and protein sequences were preserved; output
record headers, lengths and sequence hashes were checked. Source versions,
configuration, code commit and output fingerprints are in
`IMG_requested_contig_retrieval_20261109` in the consolidated evidence. This frozen extraction result does not describe the subsequent batch mapping pass or imply that its contigs have been downloaded.

The source-file compatibility checks found RNA-specific annotation tracks and
FASTA identifiers that did not match their paired annotations. Resolve requested
protein accessions against compatible official source files; retain entire parent
contigs, including contigs with little sequence outside the coding region.

JGI Data Portal restoration uses a protected session token; IMG browser exports
use a separate browser session. Preserve accepted restoration-request identifiers.
An authentication or provider service failure is not a missing biological sequence.
The last capacity check reported no available JGI staging space despite an
available daily allowance. Source files and local cache data are preserved.


## IMG/VR: complete cache, membership overlap and batch retrieval

The complete selected **v4.1 release (IMG_VR_2022-12-19_7)** is cached: five source assets total **85,540,445,801 bytes**, including the corrected v4.1 protein FASTA and nucleotide catalogue. An authenticated single-file GET initially returned 404; JGI grouped POST ZIP download succeeded. That 404 was an endpoint failure, not file absence. The nucleotide bytes reused from v4 were verified identical by the official MD5; the corrected v4.1 protein asset was retained.

The protein index contains **220,799,163 FASTA headers / 220,413,380 distinct native gene IDs**. Metadata describe **15,677,623 viral units**; the nucleotide index covers **15,722,824 physical FASTA records**, because a viral unit can contain multiple records. BGZF sequence storage, FAI/GZI and the lookup database add about **50.60 GB** of derived files. No metadata unit is missing from the nucleotide index. Metadata's CDS total differs from actual protein FASTA headers by 3,317; the reason has not been established and the counts are not silently conflated.

IMG/VR members in DeepClust usually carry **IMG/JGI identifiers**, not a separate IMG/VR prefix. Full-database matching found **44,183,272 exact native-ID memberships**, associated with **7,673,734 viral units**. An additional 2,258,417 legacy-name candidates remain a separate class. There are **25,795 exact-ID cases with multiple taxon assignments**; native-ID overlap alone is not proof of globally unambiguous taxon provenance or a release-wide amino-acid validation. These are overlap counts within IMG, not an additional source to add to the full-database census.

For the original search subjects, **33 exact IMG/VR matches** were recovered; three further legacy-name candidates remain labelled. For expanded clusters, **all 8,564 exact-ID proteins have nucleotide records**. **8,550 now have full original scaffolds** and **14 still have only a viral region** (cache refresh 2026-11-09). The resolver uses whole viral records when they are the source scaffold and checks cached IMG original scaffolds for missing host context. The refreshed cache supplies 16 full host scaffolds covering 19 exact proteins, including 13 newly recovered scaffolds covering 14 previously unresolved proteins.

The broader candidate-inclusive export contains 9,196 proteins (8,564 exact plus 632 legacy candidates), 8,075 viral nucleotide records and 16 supplementary host scaffolds. Candidate exports are opt-in and are not counted as confirmed exact mappings. There are now 21 remaining full-scaffold gaps in that broader set: 14 exact and seven legacy cases. Original rows and fields are preserved; eight supported extra links expand 174,543 input rows to 174,551 mapping rows. FASTA lengths/checksums were validated.

The targeted parent-project acquisition has 12 projects fully cached and indexed; nine project bundles remain archived with no accepted new JGI restoration request. Globus successfully transferred a tutorial file into the cache disk, but JGI Globus staging returned HTTP 500 for both archived and restored source files. An ordinary grouped download of the same restored file succeeded; the exact staging exception is not exposed. No additional IMG/VR catalogue download is needed.

### Source-project size and the restoration failure

The selected source-project plan contains 25 files totaling **51.42 GB**: complete
bundles where available, otherwise complete annotation/assembly pairs. Of these,
16 files totaling **22.55 GB** are cached and their 12 projects are indexed. The
remaining nine archived bundles total **28.88 GB**, with individual sizes from
**0.22 to 6.26 GB** and a median of **3.19 GB**. These are source transfer sizes;
extracted FASTA/GFF and their indexes require additional space that has not been
estimated from the archive listing.

The apparently much larger projects on JGI's website include many unrequested
outputs. The inventories for the remaining source projects list **778 distinct
file IDs totaling 1.369 TB**. Alignment outputs alone account for **698.61 GB**,
including large SAM and protein-alignment tables. These inventory totals can
include additional outputs or releases; they are not counts of distinct genomic
sequence. Selecting every file in a project would download far more than the
bundles needed for gene-to-scaffold recovery. Our acquisition selects only the
full annotation/assembly bundles and reuses verified cache objects.

The blocking stage is JGI's acceptance/restoration/staging step. A file listed as
PURGED is archived on tape; a local queue does not make it provider-registered.
JGI returned generic HTTP 500 to both ordinary restoration and Globus staging
submissions, with no new request confirmed in account history. This was reproduced
with a **223.76 MB archived bundle** and an **85.81 MB already-restored GFF**.
For the same restored GFF, an ordinary grouped download returned HTTP 200, but
adding only the Globus username returned HTTP 500. Thus a large-transfer size
threshold is not established as the cause.

JGI recognizes the Globus identity, ordinary source download works, and a real
tutorial transfer to the VAST receiver succeeded. JGI reports **zero available
staging space** despite **10 TiB of unused personal daily allowance**. The browser's
ordinary restoration flow treats zero staging space as a capacity blocker; the
generic API error does not expose the actual backend exception or prove that it
also causes the Globus failure. Provider-side log/capacity investigation is needed.
No local cache cleanup or repeated token replacement is justified by these tests.
The exact payloads, paired trace IDs and receipts are referenced in the single
consolidated evidence file. Existing cached source files and indexes remain usable.

A full viral record is not automatically a full host scaffold. Proviral boundaries, coordinates and record kind remain explicit. For multi-record viral bins, membership alone may leave the protein's specific contig ambiguous; the generic resolver labels that outcome instead of choosing arbitrarily. No such ambiguity occurred in the selected exact-hit export.

One verified example, native gene Ga0256793_10153912, is 478 aa on a complete 2,007-nt linear source contig. The coding interval is nt 574–2,007: 573 nt upstream and no downstream extension because the source assembly ends there. The resolver does not invent flanks beyond that boundary.

Cache: `/netmnt/vast01/cbb01/tolstoy/IMG_VR_cache/`. `imgvr_cached_contigs.py` connects protein-membership and nucleotide indexes; the source release, candidate class and full-scaffold limitations accompany every result.

# NR: complete retrieval through internal/public fallbacks

All **1,617 requested proteins** were resolved, yielding **2,556 unique complete nucleotide records**. A missing `coded_by` in the original public-only worker had left 514 WP accessions unresolved; it did not prove nucleotide absence.

## Public and historical relationships

All 514 exact accession/versions and amino-acid sequences were validated. Batch IPG, single-accession IPG and direct ELink established official mappings for 484 proteins, linking 1,324 distinct nucleotide accessions. Of these, 1,250 were verified through metadata and 74 through full-FASTA fallback when ESummary lacked an indexed retrievable WGS record.

Single-accession IPG can expose valid INSDC rows from the requested identical-protein group without a row retaining the historical WP name. Requiring that exact WP row would discard valid links. N/A is not a nucleotide accession; transport/schema failures remain distinct from negative lookups.

For the remaining **30**, public IPG/ELink gave no location and NCBI marked the proteins suppressed because they were no longer annotated on a genome. Protein sequences remained available and matched DeepClust. The internal database retained **33 relationships leading to 32 distinct full nucleotide records**, recovering all 30. Suppression of current annotation did not erase those retained historical relationships.

## Working internal route and reusable fallback order

Legacy connection information in `/netmnt/vast01/gp/home/tolstoy/universum/interface/` enabled read-only **ID_INTERNAL_16K / IdMain** queries: exact protein SeqId/GI -> **EntrezControl..NucWPLinks** -> nucleotide GI, primary accession/version, length, BioSample and update date. Relationship states 0 and 2 are retained as raw evidence without assuming undocumented semantics.

Full-record retrieval uses **idfetch/seqfetch with ID2_INTERNAL**, explicit version, FASTA format and single-Bioseq output. An older PUBSEQ_OS configuration failed a bounded probe; the minimal ID2 configuration worked. No connection secrets are included in the repository or report.

The required order is **validated cache -> internal mapping -> public mapping if needed -> internal full-record retrieval -> public nuccore retrieval if needed**. The public fallback preserves coded_by, official single-accession IPG and ELink. Final retrieval of the remaining 484 mapped proteins completed on 6 November at 17:56 EST; overlapping batch counts are not added again to the global total.

`scripts/deepclust/nr_internal_id.py` accepts explicit inputs, connection-script path, SQL client, sequence-fetch configuration, internal/public cache paths and outputs. The legacy script is parsed for connection information, never executed. Server/database settings and operational defaults are external.

The persistent cache is `/netmnt/vast01/cbb01/tolstoy/NCBI_ID_cache/nucleotides/`. Versioned FASTAs have length/checksum receipts and per-record locks. Mapping/retrieval provenance, exact versions, full lengths and nucleotide alphabets are validated; corruption is not converted into a network miss. The final table preserves **1,619 original hit rows as 2,923 mapping rows**, reflecting official one-to-many links. Partial successes and explicit unresolved reasons are retained in future runs.

## Three suppressed-protein examples

| Protein accession | Recovered full nucleotide record | Complete length, nt |
|:--|:--|:--|
| WP_147321864.1 | NZ_QTVC01000006.1 | 200,360 |
| WP_152966734.1 | NZ_LGUF01000007.1 | 5,539,694 |
| WP_235702030.1 | NZ_JAGIVO010000061.1 | 2,306 |

The complete suppressed list remains in machine-readable outputs, not this document. These cases do not guarantee a coding-region relationship for every NR accession family; unrelated patent, PDB or Swiss-Prot protein-only records may lack a nucleotide parent.

# Sources with incomplete investigation or a different nucleotide scope

## TOPAZ

Update 2026-11-07: both requested TOPAZ proteins were resolved through the original public OSF data. Exact gene IDs occur in the original annotation of TOPAZ_IOD3_E010, and both amino-acid sequences match the source FAA records. The corresponding full contigs are 7,854 nt and 3,688 nt. Original FNA/FAA files, annotations, identifiers and validation receipts are cached in TOPAZ_cache. Public access and these two exact mappings are verified; a general resolver for arbitrary future TOPAZ accessions remains to be implemented.

## NovelFams: NOVH3AHU and NOV2M07A

The selected metadata assets from [Zenodo record 10242439, v2](https://zenodo.org/records/10242439) are fully downloaded and checksum-verified: **eight files / 3,148,388,377 bytes**. They contain family protein FASTAs, family trees/statistics, taxonomy, functional/habitat predictions, plasmid/phage predictions and pLDDT values. Large HMM and structure bundles were not needed for this metadata request.

NovelFams is a protein-family resource derived from actual nucleotide genomes, MAGs and SAGs, not a Plass-style protein-level assembly. Its Zenodo metadata bundle does not contain the complete original genome/GFF collection. Recovering DNA still requires the original UHGG, GEM, GMGC/GMGB, GTDB or other source assembly and a verified gene-to-contig relationship. The study advertises standardized genome and gene products, but its Downloads page returned HTTP 404 during this audit; no stable global original gene-to-contig export has been verified.

Family FASTA headers preserve source, genome and native gene identifiers. The NOV2M07A archive contains the exact GEM gene `3300013902_6_00463` and its matching protein, but that header does not identify a parent contig. The context API supplies coordinates for some genes while omitting contig names; a genome ID or coding coordinate alone is insufficient.

For NOVH3AHU, the original UHGG v1.0 embedded GFF maps GUT_GENOME254156_00140 to **GUT_GENOME254156_1**, a full **153,351-nt contig**, with an exact annotated-CDS translation. The other requested member belongs to GMGB genome GMBC10.039_862; genome and exact protein are available but the original parent-contig mapping remains unresolved. NOV2M07A's GEM member also remains unresolved. These are provenance gaps, not evidence that nucleotide genomes never existed. No sequence remapping to newer assemblies is used.

Cache: `/netmnt/vast01/cbb01/tolstoy/NovelFams_cache/`; the immutable download receipt, inventory and original family headers preserve the release and evidence.

## MGV and GPD

MGV: 2,356 requested proteins mapped to 1,620 catalogue records. Its prepared release has an exact membership index covering 11,837,198 proteins and 189,680 viral records.

GPD: 2,283 requested proteins yielded 1,587 full catalogue nucleotide records. The current GPD adapter does not yet have an independently validated all-protein membership index or dedicated global cache.

Both provide viral nucleotide records. A full viral record is not necessarily the full original host scaffold. MGV explicitly removes prophage host flanks; recovering those requires the original assembly and verified scaffold coordinates. Report this scope limitation instead of calling a viral region a complete bacterial contig.

## MetaEuk and Tara coverage

All **29 requested MetaEuk proteins were retrieved on 26 full original Tara contigs**. The source pass completed at 14:56 EST on 6 November, and current task state confirms completion. The publisher supplies the original 2019_11 Tara eukaryotic target contigs longer than 5 kb in a 3.54-GB compressed file. The exact-ID extraction procedure is validated for this input/release. Protein IDs can contain a reference-protein run accession as well as the actual target-contig run accession, so parsing the first ERR/SRR token is unsafe.

DeepClust lists no separate complete Tara input. Tara-derived proteins enter through MetaEuk, SMAGs and other contributing collections, including verified OM-RGC routes. This establishes representation, not exhaustive coverage of all Tara catalogues or releases. Completeness requires a defined Tara release and an inventory comparison against DeepClust members.

# IMG/JGI interface calls: reusable reference

This section inventories the interfaces used, inspected or configured in this
project. It is not a catalogue of every IMG website function. Browser calls are
described from the inspected forms and saved retrieval evidence. The public file
and download OpenAPI schemas were fetched again on **2026-11-10**. Availability
observations retain their test dates; documentation availability does not prove
that an authenticated restoration or transfer currently succeeds.

## Authentication and base addresses

**IMG/MER browser interface:** `https://img.jgi.doe.gov/cgi-bin/mer/main.cgi`.
Authenticated protein pages, carts and Workspace use the user's saved browser
cookies. The current workflow uses the `mer` namespace; older source settings
also contain `/cgi-bin/m/main.cgi`, which must not silently replace the verified
session's namespace. The cookie file is protected and remains outside Git.
Browser sessions have no dependable lifetime established by this project.

**JGI file API:** `https://files.jgi.doe.gov`. **JGI download service:**
`https://files-download.jgi.doe.gov`. Authenticated API calls use an
`Authorization: Bearer TOKEN` header. The Data Portal token is separate from IMG
browser cookies. Session tokens can be copied after login at
[JGI Data Portal](https://data.jgi.doe.gov/). For the requests below, `TOKEN`,
`FILE_ID`, `DATASET_GROUP`, `TOP_HIT_ID` and `REQUEST_ID` are placeholders to be
replaced from protected credentials or current provider responses.

The inspected browser/client identity call is `GET /whoami/` on the file API.
It supports checking the active identity and available restoration capacity;
it is not a protein-to-scaffold lookup. Use **tolstoy@nih.gov** for this user's
JGI/Globus identity and notifications. Identity and capacity observations must
be dated rather than treated as permanent account properties.

The configured OAuth refresh call is a form POST to
`https://auth.jgi.doe.gov/auth/realms/jgi-web/protocol/openid-connect/token`,
with `grant_type=refresh_token`, `client_id=jgi-jdp`, and the protected
`refresh_token`. `jgi_token_refresh.py` requires a valid OAuth response containing
a refresh token; an access token alone cannot renew itself. This refresh does
not renew the separate IMG browser session. Credentials and refresh bodies are
never included in this report or in repository examples.

## Scaffold detail and full-DNA controls

The batch response supplies the official scaffold link, ID, taxon and full
length. Follow that returned same-origin link when inspecting a scaffold, then
use the actual full-DNA export control. Individual protein-page request formats
and their earlier measurements are retained in the individual-method appendix.

## Scaffold Cart: list, upload, export and remove

Start with `GET main.cgi?section=ScaffoldCart&page=index`. Subsequent browser
operations submit the **actual form action, HTTP method, hidden fields and
button value found on that page**. The following names identify the inspected
controls; they are not standalone REST endpoints. Hard-coding a POST containing
only a button name can omit required session/form fields.

| Operation | Inspected controls | Required payload / result |
|---|---|---|
| Read cart rows | Page-provided YUI DataSource URL and initialRequest | GET its JSON records; follow startIndex/results pagination through totalRecords |
| Upload exact scaffold IDs | _section_ScaffoldCart_uploadScaffoldCart | Multipart text file in the discovered file field; verify exact returned IDs and lengths |
| Export full scaffold FASTA | _section_ScaffoldCart_exportFasta | Repeated scaffold_oid selections plus export_type=fna-scaffold; retain hidden fields |
| Remove selected saved records | _section_ScaffoldCart_removeFromScaffoldCart | Repeated scaffold_oid selections for the exact entries authorized for removal; verify remaining membership |

The upload file contains the header and actual records only. Metagenome lines
are **space-delimited** and contain all three fields:

```text
Scaffold ID
3300027877 assembled Ga0209293_10000022
```

An isolate scaffold uses its numeric scaffold ID alone. These namespace rules
come from IMG's cart instructions. A numeric isolate entry must not be invented
from a metagenome ID. The inspected cart selection value for a metagenome is
`TAXON assembled SCAFFOLD`, submitted as the `scaffold_oid` field.

The cart capacity is **25,000 scaffolds**; the tested immediate FASTA export
accepts **at most 10 selected scaffolds per request**. This export returns FASTA
directly or within an HTML preformatted block. Every expected ID, full length and
nucleotide alphabet is checked before durable publication. Removal happens only
after saved full records have been verified and when explicitly authorized.

Cart reads are stateful. The project observed a failed immediate verification
of one upload batch, followed by a later read containing all requested IDs. On
authorized continuation, reconcile the live cart before re-uploading. That
observation does not establish the server-side cause of the earlier failure.

## Other inspected browser routes: Workspace and Gene Cart

**Workspace scaffold sets:** `GET main.cgi?section=WorkspaceScafSet&page=home`.
The inspected import route is the same namespace's `xml.cgi`, with
`uploadFile` and the page's preview/confirmation fields, including
`selected_import`. Follow the current page rather than inventing its action or
hidden values. A tested set import succeeded. The tested background full-scaffold
FASTA submission used `_section_WorkspaceScafSet_scaffoldSetFastaJob`; the
Scaffold Cart adapter also retains the separately configured
`_section_WorkspaceScafSet_scaffoldFastaJob` control. These names belong to
different forms and must not be substituted for one another. The tested
340-scaffold background export failed in JGI's worker because `Bio/Perl.pm` was
missing. Successful job registration therefore did not establish a FASTA result.

**Gene Cart, retained as an inspected alternative:**
`GET main.cgi?section=GeneCartStor&page=geneCart`. Its inspected form controls are
`_section_GeneCartStor_uploadGeneCart` (upload),
`_section_GeneCartStor_setGeneOutputCol` (column selection) and
`_section_GeneCartStor_deleteSelectedCartGenes` (removal). Mapping columns use
`scaffold_field_col=scaffold_oid` and `scaffold_field_col=seq_length`; the resulting
table exposes GeneID, GenomeID, ScaffoldID and ScaffoldLengthbp. These operations
change Gene Cart. **The current batch mapper does not use these Gene Cart operations or modify
the user's carts.** Listing them here is documentation,
not a request to process all genes or build a gene index.

## Primary batch-mapping interface

`GET main.cgi` with `section=MetaGeneTable`, `page=showExpandGeneTable`,
`expand_gene_table=inc_gene_scaf` and repeated `gene_oid` values builds the
expanded table. Its page-provided `json_proxy.cgi` URL returns the paginated
mapping rows. The primary IMG/M section above contains the full procedure,
configuration, input/output contract, permanent cache and measured validation.
Neither request modifies a cart. This route is in production use; the older
individual-page route is retained in the appendix.

## Project metadata, file discovery and IMG/VR inventory

These calls discover projects or files. Their responses do not independently
establish a protein's parent scaffold.

| GET request | Purpose and important fields |
|---|---|
| files.jgi.doe.gov/search/?q=Ga0209293&x=10 | Project/file search; retain dataset group, selected file _id, current top_hit, file size/checksum/status and project metadata |
| files.jgi.doe.gov/img_file_list/?img_taxon_oid=3300027877&api_version=2 | IMG-specific file inventory by numeric taxon; also supports documented ITS project filters |
| files.jgi.doe.gov/search/?f=img_taxon_oid&q=3300027877&api_version=2 | Field-specific taxon search when the GOLD label is insufficient |
| files.jgi.doe.gov/search/?datasets=Custom_MPI-IMG_VR&api_version=2&x=50 | IMG/VR file inventory; select the exact release/file IDs from metadata |
| img.jgi.doe.gov/cgi-bin/genomesMetadata.cgi?ids=3300027877 | IMG project metadata; numeric taxon IDs, including comma-separated IDs |
| gold.jgi.doe.gov/download?mode=site_excel | GOLD bulk workbook containing analysis projects and IMG links |
| gold.jgi.doe.gov/download?mode=sra_biome_img_excel | Supplementary SRA/biome/IMG metadata workbook |

Follow provider pagination and inspect complete file lists before declaring a
project/file absent. `organisms[].files[]._id` is a download/restoration file ID;
the dataset/group ID and its `top_hit._id` provide grouping context. Neither is
an IMG protein ID. A search group can contain related files from several analysis
projects, so exact project and file-role matching remains necessary.

## File restoration, request history and downloads

The routes below use **Bearer authentication**, not IMG browser cookies. Paths
beginning `/request_archived_files` are on `files.jgi.doe.gov`; paths beginning
`/download_files` are on `files-download.jgi.doe.gov`.

| Method and path | Purpose / body |
|---|---|
| POST /request_archived_files/ | Restore selected archived files; grouped ids body below |
| GET /request_archived_files/requests/REQUEST_ID | Poll the provider request ID, preferably using its returned request_status_url |
| POST /request_archived_files/requests/ | Query several request IDs; JSON body with request_ids array |
| GET /request_archived_files/requests/history/ | Read the authenticated user's restoration request history |
| GET /download_files/FILE_ID/ | Download one selected file; returns an attachment when available |
| POST /download_files/ | Grouped download of selected files; can return a ZIP; also supports the documented Globus option |

Example grouped JSON structure for restoration or ordinary grouped download:

```json
{
  "ids": {
    "DATASET_GROUP": {
      "file_ids": ["FILE_ID"],
      "top_hit": "TOP_HIT_ID"
    }
  },
  "api_version": "2",
  "send_mail": false
}
```

Obtain every grouping/file identifier from the same current inventory response.
Persist the accepted request ID, exact selected files, status URL and timestamps.
A local queue is not proof of provider acceptance. File states such as PURGED,
RESTORE_REGISTERED and RESTORED must remain distinct. Sequence retrieval through
Scaffold Cart is separate from restoring a complete project assembly from tape.

For safe command templates, `JGI_HEADERS` denotes a protected file containing the
complete Authorization header, and `PAYLOAD` an explicitly prepared JSON file:

```bash
curl --header @"$JGI_HEADERS" --json @"$PAYLOAD" \
  'https://files.jgi.doe.gov/request_archived_files/'
curl --header @"$JGI_HEADERS" --json @"$PAYLOAD" \
  'https://files-download.jgi.doe.gov/download_files/'
```

These are **state-changing request templates**, not commands executed to produce
this reference section. A raw token file is not interchangeable with a complete
header file. Do not include tokens in command arguments, reports or Git.

The direct single-file route returned HTTP 404 for selected IMG/VR metadata in
the historical tests despite valid authentication; grouped POST ZIP delivery
worked for those assets. Conversely, restoration/staging returned HTTP 500 in
the tested parent-project batch. Those outcomes are different interfaces and
must not be generalized to every JGI download. Check byte counts and publisher
checksums before admitting downloaded files to the persistent cache.

## Globus staging and browser-specific API routes

The inspected JGI identity lookup is
`GET https://files.jgi.doe.gov/globus/user_id/?username=tolstoy%40nih.gov`.
A successful username lookup establishes identity resolution only. For Globus
staging, the documented grouped download body additionally contains
`globus_user_name: "tolstoy@nih.gov"`. Save the returned request/status URL and
poll until ready; a `globus_download_url` alone does not prove staging completion.
Use the returned collection/path for the subsequent Globus transfer, whose
account, consent and destination permissions are separate prerequisites.

The browser client also exposed `/filerestore/` on the file service and
`/filedownload/` on the download service. They are recorded as inspected browser
routes, not substitutes for the freshly checked public OpenAPI endpoints above.
Both documented and browser-derived staging routes failed with HTTP 500 in the
saved tests; no successful workaround is claimed here. See the repository's
[Globus procedure](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/globus-jgi.md) for transfer and receiver commands.

## Delayed retries and error records

The current shared policy retries network failures and HTTP 429/5xx after
**30, 60 and 120 seconds**, allowing three retries after the initial request.
These generic values live in external `runtime_defaults.json`; an explicit job
can override `retry_delays_seconds` and `cart_retry_delays_seconds`. An empty
list disables that retry layer. Request retries cover GET reads and the explicit
full-scaffold FASTA-export POST. Authentication and identifier/length/alphabet
validation failures stop the job instead of being repeatedly submitted.

Uncertain cart-upload acceptance receives a separate reconciliation step. After
the configured cart delay, read the actual cart and check exact IDs and full
lengths. If every pending scaffold is already there, no second upload is sent.
Otherwise resend only the missing IDs. Exhausted retries retain the checkpoint
and stop. Request and cart-reconciliation retry limits are independently bounded;
a cart reconciliation read also uses the configured request retry policy.

The explicit job `request_log` is an append-only JSONL record of sanitized URL,
request timing, HTTP status or network exception class, and retry delay/attempt.
Cookies, Authorization headers and tokens are excluded. This makes a future
network failure distinguishable from the earlier generic `network_error`
status. Fixtures verify delayed recovery, retry exhaustion, no authentication
retry, safe repeat of full FASTA exports, and cart reconciliation without blind
POST repetition. The saved 11:11 failure was checked read-only: all 24 interrupted
proteins mapped successfully serially and at 24-way concurrency; its original
network exception subtype and root cause remain unestablished.

## Reusable implementation and source documentation

`map_img_requested_proteins.py`, `img_batch_mapping.py` and the explicit example
configuration implement the primary cart-independent batch mapping pass.
`run_img_mapped_downloads.py` and `download_img_scaffolds.py` perform direct
full-scaffold exports without loading, checking or changing a browser cart;
`retrieve_img_online_contigs.py` supports mapping plus direct retrieval.
All consume explicit external job configuration. `img_parallel_mapping.py`
retains individual diagnostic lookups with independent sessions. Cookie and
scaffold-page parsing remain in `img_scaffold_web.py`; paginated JSON mapping
tables use `img_html_table.py`, and FASTA validation uses
`img_scaffold_export.py`. Cart preparation, upload, membership checks and cleanup
code and their obsolete configuration/tests have been removed. The literal
provider export action still contains `ScaffoldCart`; no browser cart is needed.
No fixed session expiry or maximum server concurrency is inferred from this.

Primary references: [JGI file API schema](https://files.jgi.doe.gov/apidoc/?format=openapi),
[download API schema](https://files-download.jgi.doe.gov/apidoc/?format=openapi),
[JGI API tutorial](https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial),
[IMG download guidance](https://sites.google.com/lbl.gov/imghelp/home/download),
[IMG Workspace guide](https://img.jgi.doe.gov/docs/IMGWorkspaceUserGuide.pdf) and
[GOLD downloads](https://gold.jgi.doe.gov/downloads). The two fetched public API
schemas and their SHA-256 fingerprints are preserved under
`IMG_cache/interface_reference_20261110/`; the consolidated evidence links them.
Browser form details are empirical project observations, rather than a claim
that IMG guarantees a stable public sequence API.

# Metadata coverage across sources

A searchable project catalogue is distinct from a global protein-to-contig relation. The following inventory describes what is local, independently of whether an example hit has been resolved.

| Source | Metadata available locally | Boundary of coverage |
|:--|:--|:--|
| IMG/M + GOLD | Public project catalogues; searchable 2.3-GB SQLite; 249,898 IMG dataset records | Project/taxon descriptors and cached source-file inventories; source coverage incomplete |
| IMG/VR | Complete v4.1 sequence/host metadata and protein membership | Complete selected release; host-flank and multi-record-bin limits remain |
| MGnify | Complete 2026_07 occurrence Parquet, 546.65 GB | Requested subset indexed; occurrence absence differs from sequence absence |
| AGNOSTOS | Complete selected release inspected; source mappings, contextual tables and protein headers/indexes retained | No original HMP/OSD/Malaspina nucleotide assembly bundle; source identifiers do not supply DNA |
| MGV | Published contig/sample/host/protein-cluster metadata and exact membership | Viral catalogue, not universal host-genome context |
| Metaclust | Complete OM-RGC v1 crosswalk, 8.35 GB; targeted external cross-references | No single complete map for every contributing source |
| TOPAZ | Public repository inventories and selected original annotations | Global arbitrary-protein resolver remains incomplete |
| NR | Targeted versioned mapping/record caches; read-only internal DB access | The complete remote NR relationship database is not downloaded locally |
| MetaEuk | Release/source information and original target nucleotide catalogue | Exact IDs encode the target source; no separate global mapping DB acquired |
| GPD | Full nucleotide catalogue cached/indexed | No independently validated global all-protein membership table |
| SRC / MERC | SRA-run information and LOGAN presence evidence | No supplied native protein-to-nucleotide-contig relation |
| NovelFams | Eight published protein-family/annotation metadata files, 3.15 GB | No verified complete original genome/GFF mapping export |

The IMG/GOLD search database has 460,567 GOLD analysis records and 637,738 sequencing-project records in addition to IMG datasets; record classes overlap and are not unique project counts. Full-text search spans 1,348,203 indexed records. Comparing current public IMG project labels with DeepClust found 19,205 of 19,209 direct Ga labels; the four not represented were Ga0006864, Ga0455834, Ga0480442 and Ga0480448. Absence from the current public catalogue does not establish deletion, privacy status or missing nucleotide files.

# Operational rules and remaining work

1. **IMG/M:** retrieve requested full contigs using retained source files. Keep project identification, source-file availability and exact protein-to-parent mapping separate. Provider restoration/staging failures do not justify deleting the local cache.
2. **IMG bulk interface:** retain the provider-side BioPerl failure and small-export benchmarks as evidence. Do not confuse the 25,000-ID cart capacity with the 10-scaffold immediate FASTA limit. Persist complete source bundles and indexes; retain restoration request identities and retryable failures.
3. **MGnify:** investigate original/historical mappings for 7,882 IDs absent from both current sequence and occurrence catalogues, and the 1,141 historical links without saved pipeline-version provenance; the 27 former acquisition failures have recovered. Do not describe the finished current queue as still downloading metadata, or equate portal 404s with missing proteins. Recover historical official relations where available.
4. **IMG/VR:** the selected cache and batch resolver are complete. Continue recovery of original host scaffolds for the remaining 14 exact cases with viral-region-only DNA, and retain taxon/bin ambiguity safeguards for future inputs.
5. **Other sources:** pursue original AGNOSTOS/Metaclust assemblies and official crosswalks; complete arbitrary TOPAZ and NovelFams mappings. SRC/MERC LOGAN tests remain labelled candidates, not official recovered parent relationships.
6. Preserve original hit fields, protein sequences, duplicate rows, all official one-to-many links, exact versions and explicit failure reasons. Report proteins, relations, nucleotide records, source files and indexes separately. Do not substitute CDS, backtranslation, homologues or unverified newer assemblies for full original source records.

# Validation, counting and provenance audit

This audit answers the fifteen review questions and separates arithmetic/reporting clarifications from checks actually performed. “Verified” below identifies the particular check, not an assertion that every aspect of a biological mapping is validated. The frozen retrieval union uses already extracted records; current index eligibility is reported separately. No provider download or NR sequence rescan was performed for this audit.

## 1. IPG20 source, release and normalization: unresolved provenance

IPG20 is a local label for an existing 20-alphabet reference lookup index derived from internal task ID-9406. The source was 24 headerless CSV files exported from the internal Cassandra table `ipg_storage.ipg_info`. The saved query selects only `hash`, using token ranges for partitioning; it has no additional biological filter. The upstream database's own eligibility criteria and a dated biological release are not recorded. Conversion ran from 2026-10-30 02:48:53 to 04:43:34 UTC; these are processing times, not a source release date.

The original conversion manifest explicitly states: **“Input digests copied without rehashing; sequence normalization and alphabet unverified.”** The converter removes the 0x prefix, lowercases hexadecimal text, sorts uniquely and compresses it. It does not inspect or normalize amino-acid sequences. Therefore identical uppercase/terminal-stop/internal-symbol semantics have not been established for IPG. An alphabet=20 index label cannot supply that missing evidence. The earlier wording implying known equivalence is corrected in this edition.

The source contained 1,328,153,134 rows: 1,328,153,131 valid unique digests, three malformed rows quarantined with source filename/row/raw bytes, and zero valid duplicates removed. No malformed digest was padded or repaired. Index content hashes and conversion receipts establish byte/procedural provenance, not sequence-normalization compatibility. The binary digest index SHA-256 is `60ac620c971ba86eee216c1f8221220378ec73217b46a48df0f5d1fbcadc1d68`; its prefix index SHA-256 is `0a554cc9409ef639cfab445ee3a69bc9105d8ab2d1c278cec305ef4a9e6d1dcc`. These are historical verified checksums, not newly rehashed index files in this audit.

## 2. DeepClust full-row coverage: verified, zero skipped/rejected rows

All 19,388,011,922 DeepClust rows have completed A20 digest receipts. The audit reconciled 1,816 contiguous chunks covering all 116,210 row groups, with contiguous source-row offsets and exactly 32 digest bytes per row in every chunk receipt. The sorted-output receipt also records that full input count. The native worker aborts a chunk on an invalid/null/empty sequence; it has no skip or quarantine branch. Thus the completed run has zero rejected or skipped rows, rather than an unreported reject set. The three malformed IPG digest rows above are a separate input-validation issue.

Raw digest chunks were deliberately pruned after completion at the user's request; their per-chunk row counts, byte counts and SHA-256 receipts remain. This coverage audit uses those receipts and code, rather than recalculating all proteins or claiming an independent second full Parquet pass.

## 3. Category multiplicity: exact reconciliation from all masks

The saved final mask summary includes all 256 eight-bit mask counts. Grouping each mask by its population count gives:

| Number of categories, including Unclassified | Unique input hashes |
|:--|--:|
| 0: absent from computed NR digest set | 73,838,163 |
| 1 | 713,251,585 |
| 2 | 96,329 |
| 3 | 164 |
| 4–8 | 0 |

Multicategory hashes = 96,329 + 164 = **96,493**. Extra category memberships = 96,329 + 2 x 164 = **96,657**. Total memberships = 713,251,585 + 2 x 96,329 + 3 x 164 = **713,444,735**; distinct matched hashes = 713,251,585 + 96,329 + 164 = **713,348,078**. Thus the two previously reported figures are consistent; the 164 three-category hashes explain the difference. This is a reporting clarification, not a scan-validation failure.

## 4. Purpose of NR_outside_input: implemented set versus broader goal

The implemented export follows the later explicit instruction to report NR hashes not present in the supplied input list, with one accession per hash and category. With D=DeepClust digests, I=imported IPG digests, H=I minus D, it is **N minus H**, equivalently N minus (I minus D). It provides classified NR representatives outside that specific missing-IPG input for downstream inspection. It can contain DeepClust sequences and must not be used as an inventory of sequences absent from DeepClust.

The broader earlier question about NR sequences absent from DeepClust is a different set, **N minus D**, which has not been calculated by this export. Answering it requires a direct membership comparison against D. No alternative set was silently substituted during this audit.

## 5. Unmatched IPG digests: no original-accession investigation yet

The 73,838,163 digests are absent from D and from N calculated with the stated local normalization. The imported CSVs, text list and binary index contain hashes only, without accessions or protein sequences. There is no supplied reverse map from those hashes to original accessions. SHA-256 itself is not reversible. Tracing them requires the upstream IPG/hash-to-member relationship or an original sequence/accession export, followed by same-record hash validation.

No accession-based sample of these unmatched hashes has yet been investigated. Source/release differences, historical removals and incompatible normalization remain possible explanations, not measured contributions or established causes. In particular, the conversion date is insufficient to infer that a sequence was removed between two biological releases. This is a substantive validation/provenance gap.

## 6. Five stop-byte records and five replayed volumes: complete stream coverage

Before the correction, the native parser inspected every character of each normalized sequence and rejected any byte above 127, including 0xFF. A volume completion receipt was published only after both BLAST producers and the native scanner exited successfully and the sequence count equaled the pinned volume metadata. Therefore the 177 successful strict-parser volumes were explicitly byte-checked over their complete sequence streams and could not contain an unhandled 0xFF. They were not merely assumed clean from a sample.

The five failed volumes each stopped at one offending OID. Same-pinned-OID FASTA comparisons proved the decode. Replaying all five from their beginnings with the corrected parser then audited the complete remaining streams, logging every associated accession. The replay found only those same five records and 19 encoded bytes in total. The other 177 volumes did not require a second corrected-parser scan; their old strict-completion evidence is sufficient for this specific byte condition. This establishes the formatter issue's extent in the pinned scan, not a general biological quality assessment of NR.

## 7. Example query, search settings and expansion counting units

The example has one query, **XPO98011.1**, “terminase [Thomasclavelia phage TR-TP1]”, **609 amino acids**. The query FASTA SHA-256 is `4640d731445cf7487e9c345e3d519f414c18ce3394005956ca81be7271a45a39`. DIAMOND 2.2.8 blastp searched all **53 representative BLAST volumes**, comprising 1,697,450,317 representative sequences and 170,880,450,020 residues. This was not a search of the all-member BLAST database; complete members were retrieved afterward from Parquet.

Each shard used eight threads, `--very-sensitive`, `--evalue 0.01`, `--max-target-seqs 0`, `--max-hsps 0`, `--block-size 0.5`, `--index-chunks 4`, and the full database letter count as `--dbsize 170880450020`. No explicit minimum identity or query/subject coverage threshold was supplied. Standard engine behavior beyond these explicit settings is not recast as an extra threshold. Shard commands, return codes, alignment counts and output digests are retained.

The merged output contains **671 alignment rows, 670 unique subjects and 670 cluster keys**. Cluster expansion found 566 keys in the precomputed cluster index and verified 104 additional keys directly against the sequence Parquet; the 104 were not dropped. In total there are **174,305 physical cluster-member rows and 174,305 unique member accessions**, including 62 singleton clusters. The sole repeated subject is **Mgnify_MGYP003380838101**, with two alignments and a 238-member cluster. Preserving the original alignment multiplicity produces 174,305 + 238 = **174,543 output rows**. Those extra rows do not represent 238 new proteins.

### Mandatory coverage fields and the November 11 repeat search

Every new DIAMOND submission now retains the original twelve columns and
appends **`qlen`, `slen`, `qcovhsp`, `scovhsp`**. Lengths are the full query and
subject protein lengths; percentages are native DIAMOND coverage per reported
HSP. Coverage from separate HSPs is not combined into a union. No query/subject
coverage filter is applied. The original query SHA-256, 53 representative
volumes, eight threads per shard and all original search thresholds were reused.

The rerun completed all **53 shards**, producing **671 alignment rows and
670 distinct subjects** in **450.95 seconds (7 min 31 s) including queue time**.
Worker compute span was 438.23 seconds. Projecting onto the original twelve
fields gives SHA-256
`c7119278edac758e9c831e5547a1602e1d275e9d49756ce681c9ca810e750f4d`,
identical to the previous output: no original hit row was lost or modified.

| Coverage over all 671 reported HSPs | Minimum | Median | Maximum |
|:--|--:|--:|--:|
| Full-query coverage (`qcovhsp`) | 7.1% | 25.1% | 93.1% |
| Full-subject coverage (`scovhsp`) | 2.5% | 65.8% | 98.8% |

No reported HSP spans both endpoints of the full query or full subject
(0 query-complete, 0 subject-complete, 0 complete on both). These exact-coordinate
counts avoid interpreting rounded percentages as proof of full coverage.
The [query-coverage histogram](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/figures/XPO98011.1_query_coverage_distribution.png)
uses twenty 5-percentage-point bins over 0–100%, counting each reported HSP once;
its counts sum to 671. Each bar is stacked by E-value band; colored segment
heights give HSP counts. Band upper bounds are `1e-20`, `1e-10`, `1e-5`, `1e-3`
and `1e-2`, with **146, 161, 156, 121 and 87 HSPs**, respectively. The palette
matches the earlier E-value pileup figure. Query-coverage mean is 29.7624%. The
[complete labeled hit table](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/data/XPO98011.1_diamond_hits.tsv)
retains all sixteen fields. The plotting script, external configuration,
retention check, native field probe, scheduler receipts and coverage statistics
are preserved under `DIAMOND_coverage_rerun_20261111` in the project evidence.
For cluster expansion use `--hits-manifest` to preserve the full schema; these
coverage values describe the searched representative, not an independent
alignment of every expanded member.

## 8. Deduplicated IMG-wide recovery totals

These protein-level totals describe the frozen joined export snapshot. The
ongoing standalone scaffold-cache recoveries reported above have not yet been
rejoined to all protein rows; their physical-scaffold counts are separate.

Join by full DeepClust protein accession, excluding the 632 labeled IMG/VR legacy
candidates. The IMG/M exports cover **15,122 proteins**, exact-ID IMG/VR covers
**8,564**, and their intersection is **1,319**. The fifteen newly resolved
original-hit proteins are additional to the earlier source exports.

| IMG-wide protein measure | Deduplicated proteins |
|:--|--:|
| Any identifier-resolved, checked nucleotide record | **22,367** |
| At least one full original scaffold | **22,353** |
| Viral region only, no full original scaffold recovered | **14** |

Check: 15,122 + 8,564 - 1,319 = 22,367; 22,353 + 14 = 22,367. Checks establish
source identifiers, nucleotide record integrity, length and sequence digests.
They do not establish universal supplied-protein/translated-CDS agreement.

## 9. What retrieved protein means, and occurrence limits

A provider summary's retrieved-protein count means **at least one valid nucleotide result for that protein**, unless the summary explicitly states stronger completion. It does not prove all possible official occurrences were recovered.

| Provider / route | Occurrence selection and completeness boundary |
|:--|:--|
| NR | Public route uses coded_by first, consulting IPG/ELink only if needed. Internal WP route retrieves every row returned by its version-specific NucWPLinks query and records partial failures, but global all-occurrence coverage was not independently audited. A coded_by success does not imply an exhaustive IPG census. |
| IMG/M | Returns all complete locally indexed exact gene-to-contig/version relations. Other projects/versions outside the cache are not searched exhaustively. |
| IMG/VR | Uses all matching entries in the selected release's header index. Legacy/taxon/bin alternatives are labeled; candidate export was explicitly enabled for the recorded batch. |
| MGnify | Completed-release lookup reads all listed occurrences per protein. Analysis queries follow links.next and select the first successful compatible analysis per location; exact ENA fallback preserves the original versioned parent. Partial outcomes retain failed-occurrence diagnostics. The final audit establishes all 56,306 pinned occurrences recovered for 41,343 mapped proteins; it does not cover other releases or the 7,882 absent accessions. |
| AGNOSTOS / MetaEuk / TOPAZ | Exact original source mapping within the selected source assets; success of the supplied parent relation is not a universal cross-database occurrence census. |
| Metaclust | Mixed routes: embedded accession, original source crosswalk and UniParc cross-reference recovery. Enumeration/availability is route-specific; no global exhaustive occurrence guarantee. |
| MGV / GPD | Catalogue protein/genome identifier selects the corresponding complete catalogue record, not every genomic occurrence of an identical protein. |
| NovelFams | The recovered UHGG case follows its exact original gene and parent; remaining source mappings are unresolved. |
| SRC / MERC | No official nucleotide-parent recovery. Two authorized alignment trials are candidates and excluded from official successful-protein counts. |

The standard worker's `--limit 0` means all input proteins, not all occurrences in every provider. MGnify's representative-search endpoint is a separate discovery API with a capped single-page result; this workflow's release occurrence lookup does not use it. Counting a completed task or saved FASTA must not substitute for an occurrence-completeness audit.

## 10. Amino-acid validation versus identifier and nucleotide validation

| Evidence route | Supplied-protein / sequence checks established |
|:--|:--|
| IMG/M cache | Exact native gene attributes in GFF to scaffold; indexed nucleotide ID/length/alphabet checks. No systematic supplied-AA comparison or CDS translation. The frozen extraction used verify_objects=false; source import checksums and per-extraction contig digests are distinct evidence. |
| All 8,564 exact-ID IMG/VR matches | Native-ID/header membership, nucleotide-header taxon agreement, no selected cross-taxon or bin/contig ambiguity, extracted record length and SHA-256 checks. **No supplied-AA equality or translated-CDS validation was performed.** |
| MGnify | Direct protein-API path compares source protein sequence, ignoring terminal asterisks. Bulk occurrence path trusts exact release identifiers and checks nucleotide length/coordinate bounds, without comparing supplied AA. The task records distinguish 1,141 API-evidence links, 55,163 release-occurrence links and two exact-version ENA fallback links; these are links, not unique proteins. |
| NR public mapping and prior protein audit | Compares requested versioned source protein sequence with supplied AA, ignoring terminal asterisks. This establishes source-protein equality, not translation of every retrieved nucleotide occurrence. Internal NucWPLinks itself supplies authoritative relations and full-record accession/version/length checks, not a new AA/translation check. The prior audit covered the 514 unresolved-at-that-time proteins, with no incomplete checks; the earlier 1,103 followed public mapping. |
| Metaclust UniParc routes | Source UniParc AA comparisons; GenBank protein comparisons where available; 25 BV-BRC cases additionally match AA MD5 and the original CDS nucleotide MD5 within the full scaffold. This is not a claim that every Metaclust route was translated. |
| TOPAZ | Both recovered original FAA entries matched the supplied proteins under terminal-stop normalization. |
| NovelFams UHGG | Original GFF CDS was translated with strand/phase and start-codon handling, and matched the supplied AA; full parent contig retained. |
| Other original-ID routes | Authoritative identifiers and nucleotide extraction checks; no systematic per-protein AA or translation audit established for the full batch. |

The IMG/VR receipt states explicitly that protein-to-nucleotide translation/AA identity was not tested. All selected exact exports had zero taxon-ambiguity flags and zero contig-ambiguity flags; exact-ID is a provenance claim, not a claim of exact AA equality across annotation releases. Full DeepClust IMG/VR membership outside this example does contain ambiguous taxa, which remain separately labeled. Source-protein equality, nucleotide integrity and CDS translation are three different validation levels.

## 11. Sequence context: distinguish record kinds

| Record kind | Recovered evidence and contextual limit |
|:--|:--|
| Full original assembly contigs/scaffolds | IMG/M, whole-scaffold IMG/VR, MetaEuk, TOPAZ and verified original-source routes. Entire source records are retained; an assembled contig is not necessarily a complete chromosome or genome. |
| Full nucleotide records, molecule type not globally audited | NR: 2,556 unique records / 2,921 protein-record links. Accession/version and full length checked. DNA versus RNA/transcript type was not systematically summarized and must not be inferred from the word full. |
| Full processed assembly contigs, molecule type not globally audited | MGnify: 53,374 unique records / 56,306 links (November 9 recovery). Full parent assembly contigs, not CDS windows; this report does not establish that every source assembly is genomic DNA rather than transcript-derived. |
| Complete viral catalogue records | MGV 1,620 and GPD 1,587 unique records. “Complete record” means the whole deposited sequence, not a biologically complete viral genome or full host scaffold. MGV removes host flanks. |
| Viral regions | Current verified IMG union has 14 proteins with viral-region-only context after the November 9 host refresh. Viral-region records remain separately retained even when a full host scaffold is additionally recovered; do not count these as extra proteins. |
| Original Sanger reads | AGNOSTOS recovers 133 protein-to-read links. These are full original GOS reads, not assemblies. Its other links are 3,013 source-assembly-contig links and 134 versioned nucleotide-record links after the GTDB repairs. |
| Transcript-derived alignment candidate | MERC LOGAN trial yields a 985-nt same-run candidate; it is not an official parent mapping or genomic-flank recovery. SRC's 1,880-nt candidate is likewise not an exact official parent. |

Metaclust's 1,728 successful protein-record links comprise 1,145 full nucleotide-record links and 583 original-source-scaffold links, deduplicated to 1,678 nucleotide records. Mixed/unspecified record types remain explicit until metadata establish molecule/context. There is no validated universal transcript/genomic split for all retrieved providers; forcing one would create another reporting ambiguity.

## 12. IMG original-hit retrieval coverage

Of **156 original IMG hit subjects**, **137** have exported full nucleotide
contigs and **19** remain unresolved. One requires restoration of the source project; eighteen need further
source/project checks. These counts are distinct from the
109,599 expanded IMG members and from project-file or cache-entry counts.

Source data remain cached. Retrieval outputs preserve entire nucleotide records;
TBLASTN will use full contigs rather than CDS-only sequences. Protein identifiers
and annotations provide source relationships only; they are not separate search
products. No translation validation is implied by an identifier mapping.

For the expanded set of **109,599 IMG proteins**, verified exports cover **22,367
with any nucleotide record** and **22,353 with a full original scaffold**; fourteen
have viral-region context only. Thus **87,246 expanded proteins still lack an
exported full original scaffold**. A fresh provider-file readiness classification
has not been completed for every unresolved expanded member.

## 13. Repository and evidence versions corresponding to the reviewed PDF

The original reviewed artifact (historical, not this current PDF) and its supporting evidence were committed together at **5afed98484273803b0601bea9b7fc8e6d8b143d3**. Their SHA-256 values are:

- Reviewed PDF: `b298f9b38175d287dbc7bb2b03d89917757c8d04f9642f79ec3d69deb93f938f`.
- Reviewed data/project-evidence.json: `b722f2eaa89410737e57eab3848f8e4cd1dd464dc6ff4083d08a1e1241488b7f`.

That is the report-packaging commit, not one source-code commit from which all historical work ran. The project accumulated results from older deployed working trees and successive commits. Full DeepClust hashing code entered the canonical repository at e39b610; reference-only export at febe072; NR classification at 65eafc8; the validated final stop decoder at 8748178; IMG/VR batch retrieval at 22d3039; and MGnify recovery at fe2d75b. Execution source hashes/receipts, where available, are stronger provenance than assigning all stages to the final report commit. A single clean execution commit was not captured for every historical stage; this is a reproducibility limitation, now stated explicitly.

The original validation-audit evidence is preserved at [data/project-evidence.json at 35c625e](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/35c625e1ff24f491c6f24cae409d6392b94341de/data/project-evidence.json), SHA-256:

`6e7a5490fa79301041e9efa4709bf0cd1437bdb896d7b750e86dd24c98f2ff07`

That immutable revision preserves the original validation audit and manifest. The current edition includes later provider repairs, HMP investigations and the fresh local-state audit in the consolidated evidence. Its exact scientific-evidence snapshot is [data/project-evidence.json at cc8080f](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/cc8080f57670873ffe11c41d3446dac5ea4418c3/data/project-evidence.json), SHA-256 `7a81a33681553bea869cad76d8a94235467e826292b64fed906228cb653a4b19`. Report-validation metadata may subsequently change the main-branch JSON checksum; the pinned revision avoids a self-referential PDF/evidence checksum cycle.

The November 10 online mapping batch is additionally pinned in [data/project-evidence.json at c582f08](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/c582f0837f28fa945afc0f8e2f892517ad01c9d6/data/project-evidence.json), SHA-256 `7d3a11b89e10cad177f5f05ce21a3e6735ed7f1c525228f757ad8b61f2111886`. This snapshot includes the earlier evidence plus the completed 2,000-protein batch and cart verification.

## 14. Result manifest and remaining reproducibility gaps

The single consolidated evidence file now embeds `records.validation_provenance_audit.artifact_manifest`, with **386 artifacts across 19 result groups**. It connects the IPG source conversion and index; full-row hashing/set comparison; NR snapshot, input index, taxonomy/scan identities, all 182 volume completion receipts and final TSV; all 53 search shard receipts; cluster expansion; frozen IMG/VR and IMG/M exports; each provider's requested proteins, mappings, FASTA and task summaries; and source retrieval evidence. Paths, file sizes, mtimes, hashes, validation status and known gaps remain explicit. Saved invocation/configuration records are linked where present; execution_parameters.json also contains reusable invocation examples and is not by itself proof that each historical command was executed. No credentials or large sequence files are committed.

The final compressed NR TSV was newly scanned in full for SHA-256:

`c33f656e1444d876e54cc53a046a8af2df541e945950ed22f14d3b50140bfbca`

Its size is 25,035,163,665 bytes. This file checksum is an added integrity check, separate from the production conversion's 494,636,962-row validation. The manifest includes 356 newly computed full-file checksums of selected receipts, inputs, mappings and result exports. Historical binary-IPG checksums and streamed uncompressed-text hash receipts are labeled as historical rather than falsely described as recomputed. Large original Parquet/BLAST source files remain pinned by metadata/fingerprints where full content digests were not acquired. Every configured artifact existed at audit time.

A checksum proves byte identity, not source biological eligibility, molecule type, all-occurrence recovery, or AA-to-CDS correctness. A missing validation claim is retained as a gap rather than converted into a passed check. Runtime copies of the audit and manifest are under `/netmnt/vast01/cbb01/tolstoy/deepclust_audit_20261108/`; the repository keeps the results in its one consolidated evidence file. The reusable audit and manifest scripts take explicit paths/configuration and perform no provider downloads.

## 15. Source literature, release identity and API documentation

The references below include actual source papers and official documentation. A paper supports a source description; the selected file/receipt supports the release actually used. They are not interchangeable.

| Source | Release identity established for this work |
|:--|:--|
| DeepClust | Installed full Parquet and representative BLAST assets, file fingerprints and archive verification; original contributing-source collection March–April 2022. Retrieval package pinned to b406fec8460d8044697c057bcb8c34f63549d98e. |
| IPG20 local index | Internal ID-9406 digest export, converted 2026-10-30; upstream biological release and normalization unknown. |
| NR classification / taxonomy | NR metadata timestamp 2026-11-04T04:25:00; taxonomy Last-Modified 2026-11-08 16:30:31 UTC. These are separate from the earlier targeted NR nucleotide-retrieval state. |
| IMG/M | Per-project source file IDs, versions and checksums; no single release covers every retrieved project. Current project catalogue and dated inventories have their own snapshots. |
| IMG/VR | IMG_VR_2022-12-19_7, selected v4.1 assets, source and derived-index receipts. |
| MGnify | Protein occurrence release 2026_07; sequence retrieval follows the occurrence-compatible analysis/pipeline version. |
| AGNOSTOS | agnostosDB_dbf02445-20200519 original-data archive plus exact original-source assembly identities. |
| Metaclust | Mixed original accession/source routes; OM-RGC v1 crosswalk is pinned separately. A single unified source release was not established for all hits. |
| MGV | MGV_v1.0_2021_07_08. |
| GPD | Selected whole GPD_sequences.fa.gz catalogue, retained URL/cache receipts; a numbered release was not independently established. |
| MetaEuk | Original 2019_11 target contigs, checksum-verified. |
| TOPAZ | Original OSF/EukHeist MAG assets, exact file IDs and source checksum receipts; no numbered global release asserted. |
| NovelFams | Versioned Zenodo record 10242439 and its eight-file inventory, with original family/source IDs. |
| SRC / MERC | Original Plass catalogue identifiers; separate LOGAN run-specific test inputs. No exact original nucleotide-parent release recovered. |

# References and durable records

- [Clustering the protein universe of life using DIAMOND DeepClust (Nature Methods, 2026)](https://doi.org/10.1038/s41592-026-03030-z).
- [Protein-level assembly increases protein sequence recovery from metagenomic samples manyfold (Steinegger, Mirdita and Söding, 2019)](https://doi.org/10.1038/s41592-019-0437-4): Plass/SRC/MERC; [author catalogue documentation](https://github.com/soedinglab/plass).
- [Clustering huge protein sequence sets in linear time (Steinegger and Söding, 2018)](https://doi.org/10.1038/s41467-018-04964-5): Metaclust; [author data site](https://metaclust.mmseqs.com/).
- [Unifying the known and unknown microbial coding sequence space (Vanni et al., 2022)](https://doi.org/10.7554/eLife.67667): AGNOSTOS.
- [IMG/VR v4: an expanded database of uncultivated virus genomes within a framework of extensive functional, taxonomic, and ecological metadata (2023)](https://doi.org/10.1093/nar/gkac1037); [official release description](https://genome.jgi.doe.gov/portal/IMG_VR/IMG_VR.home.html).
- [The IMG/M data management and analysis system v.6.0: new tools and advanced capabilities (2021)](https://academic.oup.com/nar/article/49/D1/D751/5943189); [official download guidance](https://sites.google.com/lbl.gov/imghelp/home/download).
- [MGnify: the microbiome sequence data analysis resource in 2023](https://doi.org/10.1093/nar/gkac1080). The [official Proteins API documentation](https://docs.mgnify.org/src/docs/mgnify-proteins-api.html) documents representative-only details, redirects, 404 meaning and the capped search endpoint. [Bulk Parquet documentation](https://docs.mgnify.org/src/docs/mgnify-proteins-parquet-queries.html) and [contig retrieval documentation](https://docs.mgnify.org/src/docs/mgnify-proteins-contig-sequences.html) support distinct bulk mapping and record retrieval paths; observed pipeline-specific behavior is additionally documented in local receipts/code.
- [Metagenomic compendium of 189,680 DNA viruses from the human gut microbiome (Nayfach et al., 2021)](https://doi.org/10.1038/s41564-021-00928-6): MGV and removal of host flanks; [selected release](https://portal.nersc.gov/MGV/MGV_v1.0_2021_07_08/).
- [Massive expansion of human gut bacteriophage diversity (Camarillo-Guerrero et al., 2021)](https://doi.org/10.1016/j.cell.2021.01.029): GPD.
- [MetaEuk—sensitive, high-throughput gene discovery, and annotation for large-scale eukaryotic metagenomics (2020)](https://doi.org/10.1186/s40168-020-00808-x); [selected 2019_11 assets](https://wwwuser.gwdguser.de/~compbiol/metaeuk/2019_11/).
- [Eukaryotic genomes from a global metagenomic data set illuminate trophic modes and biogeography of ocean plankton (2023)](https://doi.org/10.1128/mbio.01676-23): TOPAZ; [author EukHeist resource](https://github.com/AlexanderLabWHOI/EukHeist); [original OSF parent](https://osf.io/gm564/).
- [Functional and evolutionary significance of unknown genes from uncultivated taxa (Rodríguez del Río et al., 2024)](https://doi.org/10.1038/s41586-023-06955-z): NovelFams; [selected archive](https://zenodo.org/records/10242439).
- [Official NCBI IPG description](https://www.ncbi.nlm.nih.gov/ipg/docs/about/) and [taxonomy dump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz). Public IPG documentation does not establish the eligibility or normalization of this internal hash-only export.
- [JGI Data Portal API tutorial](https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial) supports file discovery, restoration and downloads. Observed cart limits and server BioPerl failures are dated local tests, not universal API guarantees.

The [consolidated supporting evidence](../data/project-evidence.json) contains the full source-count table, completed A20/IPG20 comparison and NR classification results, stop-symbol validation, ranked IMG project descriptors, IMG/VR membership/cache/retrieval records, MGnify recovery links and report validation. Provider procedures and per-source memos remain separate reusable instructions. Installed skills are under `/home/tolstoy/.codex/skills/deepclust-*/`, mirrored in the canonical repository and the earlier LOGAN deployment. Credentials, live caches and multi-terabyte data are excluded from Git.

The example's durable output root is `/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/`. NR receipts are under `nr/internal_public_fallback_20261106/`; refreshed IMG extraction is `jgi/shared_cache_extract_20261107/`; Frozen IMG/VR exact/candidate validations are under `imgvr/resolved_20261107/`; the November 9 host-context refresh is `imgvr/resolved_20261109/`, with full original scaffolds in `host_scaffolds/full_contigs.fna`. The MGnify task database distinguishes each completed and unresolved outcome. IMG server-export diagnostics remain under the project workspace's `reports/img_workspace_340_export_20261106/`.

# Appendix: individual protein-page method and earlier measurements

This appendix retains the diagnostic/individual route and its earlier completed
retrieval and concurrency evidence. The primary production mapping route is the
batch Expanded Gene List/JSON procedure in the main IMG/M section. Older helper
behavior described here does not override the current skip-and-report policy.

## Individual-page retrieval and completed 2,000-protein batch

The reusable script `retrieve_img_online_contigs.py` accepts an explicit TSV of
protein accession, native IMG protein ID and IMG taxon ID, plus external runtime
configuration. It uses a protected browser-session cookie jar to connect by HTTPS
to IMG/MER's `main.cgi`; this authentication is separate from the Data Portal
bearer token. The same base URL is reused for future lists. A new URL is not
required for every protein batch. This individual-page script requires prepared native IDs
and taxon IDs; a bare accession list without resolved taxon/project metadata is
not yet a universal input interface. The imported jar contains 20 cookies with no
explicit expiry because Copy as cURL does not carry cookie-expiry attributes;
the original browser expiry and server-side lifetime cannot be inferred from it.

1. For a metagenome protein, request `section=MetaGeneDetail`,
   `page=metaGeneDetail`, `data_type=assembled`, `taxon_oid=<taxon>` and
   `gene_oid=<native protein ID>`. Numeric isolate IDs use the configured
   `GeneDetail` route. Check that the returned Gene ID/OID/Locus Tag is exactly
   the requested native identifier.
2. Read the explicit **Scaffold Source** relationship from the protein detail
   table. Extract `scaffold_oid`, `taxon_oid` and `seq_length` from its scaffold
   link; reject a conflicting taxon, unassembled record or missing full length.
   No identifier suffix is truncated to guess a scaffold. The taxon is supplied
   by the prepared input and checked against the scaffold relationship.
3. Reuse a compatible complete cached record when its exact taxon/scaffold,
   header, full length and nucleotide integrity match. Otherwise upload the
   confirmed scaffold with header `Scaffold ID` and a space-delimited line
   `Taxon_ID assembled Scaffold_ID`. Cart membership and length are checked.
4. Export **full scaffold nucleotide FASTA**, in groups of at most ten for the
   tested immediate endpoint. Verify every requested record ID, full scaffold
   length and nucleotide alphabet; retain per-sequence SHA-256 and source links.
   Save checked batches durably. Retry transient network/server errors using
   configured delays; stop on exhaustion, authentication or validation failure. No translation or genetic-code choice is
   part of this procedure. It creates no Gene Cart entry or project-wide gene
   index.

Example: native protein **Ga0209293_100000221**, taxon **3300027877**, maps through
its official detail-page link to **Ga0209293_10000022**, a **23,676-nt** scaffold.
The superficially similar suffixes are not used as mapping evidence.

The completed run, from **2026-11-09 23:41:54 to 2026-11-10 02:32:59 EST**,
recovered full contigs for **all 2,000 requested proteins** in approximately
**2 h 51 min**. There were 2,000 protein-to-scaffold links and **1,944 distinct
taxon/scaffold records**: **727 reused from cache** and **1,217 newly downloaded**.
The difference of 56 reflects proteins sharing scaffolds. Only the 1,217 newly
downloaded scaffolds were added to Scaffold Cart; the cached ones did not require
upload. All 1,217 cart entries were independently checked against the saved FASTA
on November 10: **5,491,740 nt**. They were then removed at the user's request and
the cart was verified empty. The combined 1,944-contig FASTA SHA-256 is
`f08207c671e9fcb7dda6f88ef88b86c9c9a50d5b286bbd8487f4d101bdba2095`.

These are independently verified batch counts. They are not added to earlier
provider-wide totals until protein and contig overlaps have been reconciled.
Execution code: commit `58fae8a`. Input/configuration, completion receipts,
per-protein official URLs, outputs and checksums are recorded in
`records.IMG_online_protein_to_scaffold_2000_20261110` in the consolidated evidence.
The subsequently requested direct-export workflow reuses these permanent
relationships and common-cache contigs. Cart preparation code has been removed.

## Measured parallel mapping and resumable cart preparation

Read-only mapping benchmarks on November 10 used already verified protein IDs.
Every returned native ID, scaffold ID and full length had to agree with the
saved official relationship. All tested requests succeeded; these are small
experiments, not proof of a provider-wide concurrency limit or a long-run SLA.

| Parallel requests | Protein lookups | Elapsed seconds | Lookups/second |
|---:|---:|---:|---:|
| 1 | 12 | 21.95 | 0.55 |
| 2 | 12 | 11.18 | 1.07 |
| 3 | 12 | 8.28 | 1.45 |
| 6 | 48 | 30.58 | 1.57 |
| 12 | 48 | 25.67 | 1.87 |
| 24 | 48 | 24.62 | 1.95 |

The first series also tested 6 and 12 workers on 12 proteins; the longer series
above uses 48 proteins for each of 6, 12 and 24 workers. In that longer series,
median individual-request latency rose from 3.14 seconds at 6 workers to 5.73
at 12 and 11.56 at 24. Aggregate throughput improved only about 4% from 12 to
24 workers. Thus this sample shows a throughput plateau, without establishing
its server-side cause. That earlier cart job used 24 workers, the fastest individually tested
setting in this series. Future jobs take their worker count from explicit configuration.

Each thread owns an independent authenticated HTTP session. Only protein-detail
GET requests are concurrent. Cache checks, cart uploads and membership checks
remain serial. A bounded window prevents an unbounded request queue. Transient
errors first receive configured delayed retries; exhausted retries or
nontransient failures cancel unstarted work while in-flight reads finish.

Resume uses the same input fingerprint and scaffold target. Durable mappings
are reconstructed and reconciled against live cart IDs and full lengths before
continuing at the saved input offset. Previously added and pending scaffolds
are retained, with deduplication. Unknown cart entries cause a stop. Fixtures
cover independent sessions and bounded concurrency, bounded delayed retries,
nontransient-error stops, and resume across a partially uploaded mapping batch.

Benchmark settings, samples, receipts and checksums are consolidated under
`IMG_mapping_concurrency_benchmark_20261110`. The evidence snapshot is pinned at
[7480e5f](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/7480e5fa78f6655f561de9b02775826a9e237efb/data/project-evidence.json),
SHA-256 `a2ba6e0a82b510ae8c26d397dbd8b9d5fe9f27159565cfc817a4685fd6f8475c`.

## Earlier targeted-export benchmarks and Workspace limitation

Authenticated IMG/MER browser access was successfully validated. Eight of ten one-by-one test proteins yielded eight full contigs in about six minutes. The other two had a network error and a scaffold-not-in-cart result; neither establishes biological absence. Two earlier targeted tests also succeeded. These tests supersede the earlier statement that browser access was unvalidated.

The immediate Scaffold Cart FASTA endpoint explicitly limits requests to **10 scaffolds**. A 10-scaffold test yielded 90,530 nt in 9.16 seconds on retry. A 25-scaffold list succeeded as 10+10+5 requests in 45.33 seconds, yielding 102,031 nt; all sequences matched retained original-bundle contigs, ignoring letter case. The user rejected this speed for the full request. The 10-scaffold immediate-export limit is distinct from the cart capacity of 25,000 IDs.

Direct Workspace import was much faster: the 340-ID preview took 0.53 seconds and the import commit 0.90 seconds. A named 340-scaffold background FASTA export was registered in 4.72 seconds. However, the job then failed **inside JGI's background worker**, before producing sequences:

```text
Can't locate Bio/Perl.pm in @INC
SequenceExportUtil.pm line 10
scaffold-fasta-export.pl line 129
```

This is a missing BioPerl dependency in the provider's export environment, not an expired token, a missing local Python package, or proof that the scaffolds do not exist. The error must be reported accurately; repeated submissions cannot repair the provider's installation. Job evidence is retained under `reports/img_workspace_340_export_20261106/` in the project workspace. No support email was sent automatically.

## Protein and scaffold detail calls

All routes in this subsection are GET requests to the IMG/MER browser base.
They return HTML, not a documented protein-to-contig JSON API.

| Purpose | Query fields | Returned relationship/check |
|---|---|---|
| Metagenome protein detail | section=MetaGeneDetail; page=metaGeneDetail; data_type=assembled; taxon_oid=TAXON; gene_oid=PROTEIN | Exact native protein identity and explicit Scaffold Source link |
| Numeric isolate protein detail | section=GeneDetail; page=geneDetail; gene_oid=NUMERIC_ID | Native identity; scaffold/taxon relationship must be verified |
| Scaffold detail/graph | Follow the returned IMGScaffoldGraph / scaffoldGraph link | scaffold_oid, taxon_oid, assembled data type and official seq_length; preserve the actual URL |
| Direct full-scaffold DNA control | Follow its explicit DNA link or submit its current form | Accept only a whole record; where coordinates are supplied they must span 1 through full length |

Example of a complete **mapping request**, using a cookie file rather than
embedding its contents:

```bash
curl -b /absolute/private/img.cookies --get \
  'https://img.jgi.doe.gov/cgi-bin/mer/main.cgi' \
  --data-urlencode 'section=MetaGeneDetail' \
  --data-urlencode 'page=metaGeneDetail' \
  --data-urlencode 'data_type=assembled' \
  --data-urlencode 'taxon_oid=3300027877' \
  --data-urlencode 'gene_oid=Ga0209293_100000221'
```

The verified response identifies scaffold **Ga0209293_10000022**, length
**23,676 nt**, through its Scaffold Source link. The request does not return the
nucleotide sequence. The resolver verifies the exact requested protein identity
and source taxon before accepting the link. It does not derive scaffold IDs by
removing characters from protein accessions.

# Appendix: IMG browser-session expiry, renewal and recovery

## What authorizes the requests, and how long it lasts

The protein-detail and Scaffold Cart requests reuse **the user's authenticated
IMG/MER browser session** over HTTPS. A private Netscape-format cookie jar is
loaded into each HTTP session. This is separate from the JGI Data Portal Bearer
token used for project-file restoration/download and from Globus authorization.
Renewing one does not establish that the others were renewed.

The browser's **Copy as cURL** text contains request Cookie values, not their
original expiry/domain/path attributes. The importer validates the HTTPS origin,
restricts the cookies to that host and the copied CGI directory, and stores them
as session cookies without an expiry timestamp. This is an import convention;
it does not prove that every original Chrome cookie was a session-only cookie.
The saved file therefore cannot reveal either the original browser expiry or
IMG's server-side session timeout. A fixed hours/days guarantee is unavailable.

Observed on **2026-11-10 at 11:30 EST**: the saved jar had last been updated on
**2026-11-09 at 23:19 EST**, and authenticated mapping was still succeeding about
**12 hours later**. This is a dated observation, not a promised lifetime or a
prediction of when the session will expire.

## Recognizing expiry versus a temporary network failure

Network failures and HTTP 429/5xx use the configured delayed retries. An expired
login cannot be repaired merely by waiting. A 401/403 response or a recognized
sign-in page causes an authentication stop. An HTTP 200 alone is insufficient:
the page must identify the exact requested native protein and expose its verified
scaffold relationship. An unexpected response is not accepted as a mapping.
The checkpoint, durable mappings and downloaded cache files are preserved.

## User steps to supply a renewed IMG session

1. Open the [IMG/MER Scaffold Cart](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=ScaffoldCart&page=index)
   in Chrome. Sign in if required. If Chrome remains authenticated, copying a
   fresh authenticated request may suffice; logging out first is unnecessary.
2. Open **View → Developer → Developer Tools** on macOS, or press
   **Option–Command–I**. Select **Network**, then reload the IMG page.
3. Select the authenticated **main.cgi document request** in the `mer` namespace.
   Use **Copy → Copy as cURL (bash)**. Do not copy a public login page, a static
   image or a different CGI namespace.
4. Save the clipboard as a private text file. These Mac commands save text;
   they do not execute the copied request:

```bash
umask 077
pbpaste > "$HOME/img-session.curl"
chmod 600 "$HOME/img-session.curl"
```

5. Transfer the file over the established private SSH route to the agreed server
   input path below. Do not paste the copied request into chat, Git, a report or
   an email: its Cookie header authorizes access to the user's session.

```text
/netmnt/vast01/gp/home/tolstoy/IMG_cache/credentials/img-session.curl
```

## Operator steps: import, verify and resume

The deployed local importer parses the saved cURL **as text**. It does not run
the command or make a network request. The current installed command is:

```bash
/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval/.venv/bin/python \
  /home/tolstoy/LOGAN.dir/scripts/deepclust/img_chrome_session.py \
  --input /netmnt/vast01/gp/home/tolstoy/IMG_cache/credentials/img-session.curl \
  --output /netmnt/vast01/gp/home/tolstoy/IMG_cache/credentials/img_browser.cookies \
  --origin https://img.jgi.doe.gov --replace
```

This importer is presently deployed under LOGAN.dir; its location is stated
explicitly rather than implying that the helper already lives in the canonical
repository's scripts directory. The output jar is private and atomically
replaced. Use the renewed jar with the same verified `mer/main.cgi` base address.

Verify a read-only protein-detail request, including exact native ID and scaffold
link, before restarting the batch. Replacing the file does **not** automatically
refresh cookies already loaded into running worker sessions. Resume with new
HTTP sessions using the latest failed/stopped checkpoint and the same input
fingerprint; do not silently restart from an older checkpoint.

Reconcile actual cart IDs and full lengths against the saved mappings before any
upload. IMG warns that cart data are not persistent, so a renewed browser session
must not be assumed to contain the previous cart. Reuse entries still present;
restore only saved selections that are missing. Previously completed protein
lookups and verified cached nucleotide records remain reusable. The raw copied
request can be removed after successful import and validation; retain the private
cookie jar and non-secret completion/checkpoint evidence outside Git.
