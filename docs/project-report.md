---
title: "DeepClust project: installation, capabilities, results and retrieval problems"
author: "Prepared for tolstoy@nih.gov"
date: "Updated 2026-11-20"
geometry: margin=0.8in
fontsize: 10pt
colorlinks: true
---

This report describes the installed DeepClust resource, a reusable route from
query proteins to original nucleotide records, completed example results, and
the limits of those results. Its figures distinguish sequence data, identifier
relationships and reusable caches. Source-specific failures and incomplete
validation remain explicit.

<p><strong>Contents</strong></p>
<div class="toc"></div>
<div class="pagebreak"></div>

# 1. Project purpose, installation and reference data

## Purpose and capabilities

This project provides a reusable local workflow to search DeepClust proteins, expand complete hit clusters, and retrieve the **full original nucleotide contigs containing their proteins**. It preserves original BLAST fields, amino-acid sequences, duplicate rows, one-to-many relationships and source provenance for repeated searches with different inputs.

DeepClust's published collection was constructed from approximately 22.8 billion input proteins collected in March–April 2022. The installed full sequence Parquet contains 19.388 billion retained rows. DeepClust clusters proteins; it is not a unified nucleotide assembly database. Cluster membership and protein similarity do not establish a genomic location.

The workflow supports annotation-guided cluster discovery, representative or all-member sequence searches, exact member-to-cluster lookup, full cluster extraction and source-specific nucleotide recovery. Missing nucleotide results are classified as protein-level assembly, inaccessible original assembly, absent mapping, incomplete acquisition/implementation, or restricted record scope such as viral regions and Sanger reads.

## Installation and software

Set `DEEPCLUST_TEST_TMP_ROOT` to an existing writable directory on your VAST allocation. The suite creates temporary fixture databases there. NumPy, SciPy, Matplotlib, and NetworkX are included in the project requirements for plotting and graph tests.

Repository entry points remain at the root. Provider implementations are under
`scripts/deepclust/providers/`; acquisition, indexing, hashing, search, HMM,
plotting, retrieval coordination and audit tools have separate directories.
Shared primitives are in `common/`. The [maintained directory inventory](../docs/code-layout.md)
and `scripts/deepclust/layout.json` identify current helper paths. Frozen job
copies and historical receipts retain their original paths and checksums.


The upstream package `drostlab/deepclust_dataretrieval` is pinned to commit `b406fec8460d8044697c057bcb8c34f63549d98e` under `${UPSTREAM_RETRIEVAL}/`. Its isolated environment supplies PyArrow and DuckDB **1.5.6**; upstream uses an API removed in DuckDB 2.0.

Installed launchers are `${TOOLS_BIN}/deepclust-find` for annotation searches and `deepclust-extract` for indexed cluster extraction. The annotation table can locate candidate clusters by NR/UniProt names, accessions and keywords, but does not contain all member sequences. The original cluster representative is the retrieval key; an NR-linked alternate is not interchangeable.

DIAMOND **2.2.8**, `${TOOLS_BIN}/diamond-blast`, was validated against BLAST databases directly. The older DIAMOND on PATH lacked this support. Direct BLAST access avoids another multi-terabyte `.dmnd` copy.

The canonical code/procedure repository is https://github.com/NLM-DIR/deepclust-retrieval. Use the configured checkout for new work and preserve each active worker's frozen source until completion. Large databases, reusable caches and run outputs reside outside Git at explicitly configured locations.

## Installed data and indexes

All four source tar archives were extracted and verified; their tars were deleted after validation and `.tar.verified.json` receipts retained. The all-member BLAST verification completed 6 November. The extraction root is `${DATA_ROOT}/deepclust/extracted/`.

| Extracted database | Verified files | Extracted size |
|:--|:--|:--|
| DeepClustParquet | 5 | 1,984.8 GiB |
| MMseqs2 cluster database | 10 | 331.6 GiB |
| Representative BLAST | 165 | 366.3 GiB |
| All-member BLAST | 2,773 | 6,103.4 GiB |

The main Parquet links accession, sequence, cluster and global row index (`f0`–`f3`). Cluster indexes record row locations and member counts, permitting extraction without a complete sequence scan. Separate standalone centroid FASTA, cluster mappings, NR accessions and annotation assets are also installed. Source-file size alone excludes unpacked/index derivatives and temporary acquisition space.

## Complete source census

Census completed 2026-11-07. Every row of the installed full protein Parquet was scanned, reading the f0 accession column: 19,388,011,922 rows across 116,210 row groups. This is the full installed database, independent of any BLAST query.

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

# 2. From query sequences to linked FASTA records

![Figure 1. Data flow between query/search files, reference databases, provider metadata and sequence caches, and linked FASTA outputs. Final consolidated FASTA packaging remains the contract described below.](../figures/data_flow.png)

The data-flow scheme is also available separately as [a standalone vector PDF](../figures/data_flow.pdf), [PNG](../figures/data_flow.png), and [zoomable SVG](../figures/data_flow.svg). Arrows name the identifiers, sequence data and relationships passed between stores.

The main route searches representatives, then retrieves complete cluster members
from Parquet. It does not search all 19.4 billion members individually. Each
expanded member is a cluster-associated candidate: the original HSP score,
E-value and coverage describe the searched representative, not a newly computed
alignment of every expanded member. No coverage cutoff is added.

| Stage | Implementation and inputs | Durable result |
|:--|:--|:--|
| Query and search | Protein FASTA with stable query IDs; `scripts/deepclust/search/search_diamond_shards.py`; explicit engine, database-volume list, thresholds and resources | Copied `query.faa`, SHA-256, run manifest, one receipt per shard; merged `diamond.tsv` and labeled `diamond.with_headers.tsv` |
| Cluster expansion | `LOGAN.expand_diamond_hit_clusters.py`, hit manifest, full sequence Parquet and cluster index; `sseqid` is verified as the representative/cluster key | Every input hit column plus `cluster_id`, `member_id`, `member_sequence`; Available index counts/row groups checked; keys missing from the index confirmed in sequence Parquet |
| Source jobs | `prepare_nucleotide_jobs.py`; route by member accession, retain source provenance and source-specific identifier rules | All expanded rows in provider `hits.tsv`; unique accession/AA retrieval tasks in `proteins.tsv`; source manifest and checksums |
| Resolve and retrieve | Provider-specific official mappings, cached source metadata and full-sequence records; cache misses use the routes in Figure 2/table below | Supported one-to-many protein-to-parent links, source release/version, full records, evidence and typed unresolved reasons |
| Export relationships | Common provider task exporters and `export_nucleotide_hit_rows.py`; IMG/VR and IMG-specific mapping exporters retain their native evidence columns | Mapping TSV, full nucleotide FASTA, original hit rows with sequences or paths and status/reason; unresolved rows are preserved |
| ID-list retrieval | `scripts/deepclust/retrieval/retrieve_nucleotides.py`; mixed protein IDs, explicit provider configuration and common cache | Combined nucleotide FASTA, protein-to-nucleotide table, unresolved reasons and completion report; no supplied AA sequence required |
| Final FASTA pairing | Link expanded AA sequences to recovered full nucleotide records by exact identifiers | Add protein sequences and original HSP fields to the ID relationship table; the ID-only entry point does not reconstruct those missing inputs |


## What the final protein/contig pairs contain

A pair is an identifier relationship, not two FASTA records in the same ordinal
position. The protein is the complete AA sequence from the expanded member row.
The nucleotide partner is the complete official parent record. Shared contigs
and multiple official occurrences make the relationship many-to-many: keep one
FASTA record per unambiguous sequence identity and retain every supported link
in the mapping table. Include provider, release/version and taxon/assembly
context in keys to avoid merging unrelated records with the same short name.

The main ID-list entry point now provides consolidated nucleotide FASTA and
protein-to-nucleotide relationships in one command:

```bash
python scripts/deepclust/retrieval/retrieve_nucleotides.py --input proteins.txt --output results \
  --cache /path/to/shared-cache --config /path/to/retrieval.json
```

For scaffold accessions and full lengths **without nucleotide retrieval**, add
`--mapping-only`. This uses metadata adapters for IMG/M, NR, GTDB-derived
AGNOSTOS IDs and MGnify, preserves every input and returned parent, and reports
missing lengths explicitly. It uses the permanent `protein_metadata.sqlite`
cache and existing provider indexes, creates no FASTA, and never substitutes a
CDS span for full scaffold length. An already cached MGnify release can be scanned
once to index a new request. Other providers are explicitly unsupported in this
metadata-only mode; their sequence-download routes are not invoked.

The configuration template is `config/protein-id-retrieval.example.json`.
Independent providers can run in parallel. The common SQLite cache retains
verified nucleotide bytes, identifiers, evidence and outcomes across jobs.
Duplicate input rows and one-to-many relationships survive export. Unsupported
identifiers, missing provider configuration, failed occurrences and records with
incomplete genomic context remain explicit in `unresolved.tsv`. No translation
is performed. Fixture tests cover cache reuse, partial recoveries, mixed-provider
failure isolation and accession-only NR/MGnify mapping; these tests do not establish
live completeness for every provider or historical release.

This is one command from an installed repository, with source-specific adapters
underneath. External users use public NR access; IMG requires their own browser
credentials and cache/catalogue configuration. IMG/VR uses configured completed
indexes. MGnify historical recovery, special Metaclust source acquisition and
unresolved TOPAZ/NovelFams mappings still require the documented source assets
or mapping configuration. No unavailable original relationship is inferred.
Detailed setup and provider coverage are in `docs/workflow.md`.

The broader search package below also includes AA sequences and original HSP
fields. Those are not present in an ID-only input and are not fabricated by the
new entry point. Existing expansion and original-row exporters supply them.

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

## Example search and counting units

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
The [query-coverage histogram](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/XPO98011.1_query_coverage_distribution.png)
uses twenty 5-percentage-point bins over 0–100%, counting each reported HSP once;
its counts sum to 671. Each bar is stacked by E-value band; colored segment
heights give HSP counts. Band upper bounds are `1e-20`, `1e-10`, `1e-5`, `1e-3`
and `1e-2`, with **146, 161, 156, 121 and 87 HSPs**, respectively. The palette
matches the earlier E-value pileup figure. Query-coverage mean is 29.7624%. The
[complete labeled hit table](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/data/XPO98011.1_diamond_hits.tsv)
retains all sixteen fields. The plotting script, external configuration,
retention check, native field probe, scheduler receipts and coverage statistics
are preserved under `DIAMOND_coverage_rerun_20261111` in the project evidence.
For cluster expansion use `--hits-manifest` to preserve the full schema; these
coverage values describe the searched representative, not an independent
alignment of every expanded member.

### Direct search against the full all-member BLAST database

The November 11 full-database search uses the same XPO98011.1 query and DIAMOND
2.2.8, very-sensitive mode, E-value 0.01, unlimited target/HSP reporting, and all
sixteen output fields including query/subject lengths and coverage. The verified
6,103.4-GiB installation contains **896 physical volumes under 12 aliases**.
It ran as 896 independent tasks, **100 concurrent tasks**, eight threads
each (800 maximum running CPU slots), followed by a receipt/checksum-validated
merge. No coverage filter was applied. All 896 shards and the validated merge
completed on **November 11** with no failed shards. The result is
**68,586 alignment rows and 68,586 distinct subject proteins**, in **58 minutes
18 seconds** including queue time. Median query coverage is **35.6%** and median
subject coverage **89.1%**. Exact coordinate coverage spans the full query for
15 hits, the full subject for 2,033, and both for ten. All sixteen output fields
are retained. The merged TSV checksum was independently rechecked against the
merge receipt. Evidence: `DIAMOND_full896_search_20261111`.

The all-member BLAST master declares 22,788,145,167 sequences and 3,489,288,897,912
amino-acid residues. This is a different installed population from the
19,388,011,922-row Parquet. Shard E-values use the full BLAST residue count;
representative-database E-values and full-database E-values therefore use
different search spaces even when the numerical cutoff is the same.

The authors' [supplementary methods, PDF page 12](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03030-z/MediaObjects/41592_2026_3030_MOESM1_ESM.pdf)
report 22,788,215,153 downloaded records and 19,387,935,704 unique sequences after
hash-based deduplication, removing 3,400,279,449 redundant records before
clustering. This explains the scale of the installed BLAST-to-Parquet difference
of 3,400,133,245 records; it does not establish that this many distinct sequences
are missing. The installed BLAST has 69,986 fewer records than the published raw
input, and the sequence Parquet has 76,218 more rows than the published unique
count. Those smaller discrepancies remain unreconciled. An absent accession
may have an identical sequence retained under another source accession; exact
accession and exact sequence comparisons must therefore be reported separately.

### Representative expansion versus direct hits

The representative search selected 670 clusters and expanded to 174,305 unique
protein accessions. The full search returned 68,586 unique subjects. Their
intersection contains **54,086** accessions; **120,219** are expansion-only and
**14,500** are direct-only. These are exact accession comparisons, not sequence
identity or biological validation.

The complete accession-to-cluster index was validated on November 11: all
**19,388,011,922 sequence-Parquet rows**, in **256 sorted buckets (320.22 GB)**.
It retains every membership and source row-group reference. An exact batch lookup
of all 14,500 direct-only accessions took 31.8 seconds, with these results:

| Explanation for direct-only accessions | Proteins | Interpretation |
|---|---:|---|
| Accession absent from the complete sequence Parquet | 12,795 | Different accession populations; full-sequence duplicate checks below explain most of this gap. |
| Accession belongs to a cluster not selected by the representative search | 1,705 | These proteins span 117 additional clusters. None of those cluster representatives was itself a hit in the full search either. |
| Selected cluster, but member missing from its expansion | 0 | No such expansion gap was found among these 14,500 accessions. |

The largest unselected clusters contribute 734 direct-only proteins from
`Environmental_JGI_Aquatic_Ga0133547_100232134`, 271 from
`Mgnify_MGYP001622982444`, and 133 from
`Environmental_JGI_Aquatic_Ga0315320_101281142`. Even strong hits can lie outside
the Parquet accession population: `MGV-GENOME-0367863_120` has 99.5% identity and
100% query coverage, but its exact accession is absent from the index. Its full
610-residue sequence is identical to expanded member `MGV-GENOME-0367547_21`.

Using direct hits as a reference set, expansion covers **78.86%** of all direct
subjects (54,086/68,586). Among the **55,791** direct subjects accounted for in
Parquet by the verified expansion or new index, coverage is **96.94%**
(54,086/55,791). Conversely, only **31.03%** of expanded candidates have a direct
hit (54,086/174,305): 3.22 candidates per directly supported hit. Set Jaccard
overlap is 28.65%. These are comparison metrics, not biological precision/recall.

**Correction for sequence-confirmed duplicate accessions**

The direct search contains 6,133 groups (21,230 accessions) whose fifteen reported
fields other than subject accession are identical, including score, E-value,
alignment coordinates, identities, lengths and coverage. Every candidate's full
protein sequence was retrieved from its original BLAST volume, matched to its
exact title and checked against `slen`. Full amino-acid strings were compared
without trimming, residue replacement or reduced alphabets. All 8,159 candidate
accessions shared with the expansion also matched its saved Parquet sequence.
No candidate sequence remained unresolved.

Of the 14,500 direct-only accessions, **12,475 (86.03%)** have an identical full
sequence already represented in the expansion. A further **317** are redundant
copies among the remaining direct-only hits: 316 match retained proteins in
unselected clusters, and one matches another accession absent from Parquet.
Thus **12,792** redundant rows can be excluded from this comparison, preserving
their accessions and source relationships in the audit.

| Comparison | Direct hits counted | Represented / coverage | Remaining direct-only |
|---|---:|---:|---:|
| Original accession comparison | 68,586 | 54,086 / 78.86% | 14,500 |
| Exclude copies already represented in expansion | 56,111 | 54,086 / 96.39% | 2,025 |
| Collapse all confirmed duplicate groups | 55,794 | 54,086 / 96.94% | 1,708 |

The remaining 1,708 comprise the same **1,705 proteins in 117 unselected clusters**
and three retained accessions absent from Parquet:
`HostAssociated_JGI_Ga0224413_100163554`,
`HostAssociated_JGI_Ga0257091_101993541`, and
`HostAssociated_JGI_Ga0268252_11424142`. The complete-sequence comparison below
resolves all three under other expanded accessions; their sequences are present.

Identical alignment statistics alone are insufficient: **1,511 candidate groups
contain different full sequences**. Seven of the 12,482 direct-only accessions
whose statistics matched an expanded hit failed the full-sequence equivalence
check and were not counted as explained copies. For a confirmed example,
`Mgnify_MGYP000460415575`, `NR_DAZ21247.1` and expanded member
`GPD_proteome_uvig_115200_2` have exactly the same 609-residue sequence.

This correction is limited to the identical-statistic candidate groups; it is
not global sequence deduplication of either search set. The collapsed table keeps
an expanded accession when available, otherwise the lexicographically first
accession. Original hit tables remain intact. The reusable script is
`compare_hit_sequence_duplicates.py`; its audit retains all sixteen original
columns, sequence SHA-256, retained accession and exclusion flags. Evidence:
`DeepClust_sequence_duplicate_comparison_20261111`.

**Why the remaining clusters were not expanded**

The reusable `evaluate_representative_search.py` procedure was run on this query,
reusing the completed searches and verified duplicate audit. All **117 missed
cluster representatives are present** in the representative BLAST database.
None of their 1,705 hit members is its own representative, so these are not
singleton cases. The three accession-only differences are resolved by the later
complete-sequence comparison; exact accession lookup alone did not recover them.

The diagnostic retains DIAMOND 2.2.8, very-sensitive settings, BLOSUM62 and 11/1
gap penalties. It runs seeded search at the original 0.01 cutoff, permissive
seeded search, and exhaustive `--swipe` alignments with a diagnostic reporting
limit of 1e20. Exhaustive runs use each original database size: 170,880,450,020
residues for representatives and 3,489,288,897,912 for the full database. The
small 117-sequence subset's size is never substituted into these E-values.
Full gapped alignments, raw scores, bit scores, coordinates and coverage are saved.

Seeded replay at 0.01 again returns no representative hits. Exhaustive alignment
reports scores for all 117: **116 representatives still fail the original cutoff**,
accounting for **1,704 missed members**. One representative,
`HostAssociated_JGI_Ga0257077_104787072`, scores 49.3 bits with E=0.00977 in the
representative search space, but is missed by seeded search even with permissive
reporting. Its cluster contributes one member. This establishes a seeded versus
exhaustive discrepancy; the specific internal heuristic responsible is not isolated.
In the full database search space that representative's E-value is 0.199.

| Missed representative | Members missed | Best member / repr bits | Repr E-value |
|---|---:|---:|---:|
| Environmental_JGI_Aquatic_Ga0133547_100232134 | 734 | 84.3 / 37.0 | 554 |
| Mgnify_MGYP001622982444 | 271 | 129 / 36.6 | 695 |
| Environmental_JGI_Aquatic_Ga0315320_101281142 | 133 | 67.0 / 42.4 | 10.1 |
| MGV-GENOME-0372951_113 | 92 | 68.2 / 23.1 | 9.47e6 |
| NR_MBD3260355.1 | 66 | 81.6 / 45.4 | 1.30 |

Representative E-values in this table use the original representative database
size. The 271-member example's strongest member has E=1.18e-25 even in the larger
full search space, while its representative fails badly. Thus the main loss is
using the representative's query match to decide whether to expand its cluster.
This does not by itself establish why that representative and member differ in
similarity, or validate their cluster membership biologically.

Across all 1,708 retained direct-only hits, bit scores range from **50.4 to 129**
(median **62.4**), E-values from **9.27e-26 to 0.00991** (median **4.455e-5**),
and query coverage from **7.2% to 91.3%** (median **33.8%**). They are not all
borderline matches. The following comparison keeps the original representative
expansion fixed and tightens only the confidence threshold on duplicate-corrected
full-search hits:

| Full-search E-value cutoff | Direct hits counted | Missed | Recovered |
|---|---:|---:|---:|
| 1e-100 | 890 | 0 | 100% |
| 1e-50 | 7,102 | 0 | 100% |
| 1e-30 | 12,362 | 0 | 100% |
| 1e-20 | 18,494 | 35 | 99.81% |
| 1e-10 | 29,507 | 107 | 99.64% |
| 1e-5 | 43,061 | 712 | 98.35% |
| 0.001 | 51,128 | 1,282 | 97.49% |
| 0.01 | 55,794 | 1,708 | 96.94% |

The direct-only accession difference is therefore 12,792 confirmed redundant
copies + 1,704 hits behind below-cutoff representatives + one hit behind a seeded
search miss + three sequence matches under other expanded accessions = **14,500**. The reverse
difference, **120,219 expansion-only accessions**, follows from adding cluster
members without requiring their own query alignment. Their individual failures
to appear in the direct search have not been separated into below-cutoff
alignments and heuristic misses. They remain candidates, not individually
validated hits. Duplicate correction was restricted to equal-statistic groups,
and these results characterize one query rather than general protein-family
sensitivity. Evidence: `DeepClust_representative_reliability_20261111`.

For another query, generate matched representative and full searches, expand
the representative clusters, then supply their manifests, hit tables, expansion,
timing receipts and existing accession index through
`config/representative-evaluation.example.json`. Run
`python scripts/deepclust/search/evaluate_representative_search.py --config /path/to/evaluation.json`.
The procedure reuses validated mappings and duplicate receipts when supplied,
otherwise calculates them, checks representative presence, reruns the four
diagnostics, and writes per-cluster scores, a confidence table and a completion
receipt with input/configuration/output fingerprints. It retains one combined
representative FASTA, not thousands of per-protein files. The procedure and its
limits are documented in `scripts/deepclust/README.md`.

**Cluster sizes and direct member-score validation (November 12)**

The 1,705 sequence-distinct direct hits absent from representative expansion
belong to 117 clusters containing 115,328 members in total. Full cluster sizes
range from 3 to 14,167 (median 185); none is a singleton. Counts come from exact
cluster-ID lookups in the persistent `clust_idx` index, not from hit-row counts.

| Full cluster size | Clusters | Missed sequences |
|---|---:|---:|
| 2–9 | 8 | 10 |
| 10–99 | 41 | 77 |
| 100–999 | 38 | 174 |
| 1,000–9,999 | 29 | 1,441 |
| 10,000–99,999 | 1 | 3 |

An independent local DIAMOND rerun of the 1,705 exact sequences reproduced all
sixteen original alignment fields for every sequence. Bit scores range from
50.4 to 129 (median 62.4); E-values range from 9.27e-26 to 0.00991 (median
4.53e-5). Of these, 107 have E ≤ 1e-10, 709 have E ≤ 1e-5, and 1,279 have
E ≤ 0.001. The rerun used the full statistical database size and disabled
adaptive ranking; alignment took 1.43 seconds. It is a separate diagnostic.

The largest of these 117 clusters, `Mgnify_MGYP003663532258`, contains 14,167
members. Every member was extracted unchanged from the sequence Parquet and
aligned to XPO98011.1 with DIAMOND 2.2.8 exhaustive `--swipe --no-ranking`, a
permissive diagnostic E-value reporting limit of 1e100, and the full database
size of 3,489,288,897,912 residues. The histogram counts one highest-bit-score
local HSP per member; all 14,167 members have a reported alignment. Only **three**
pass E ≤ 0.01, with E-values 0.00181, 0.00302 and 0.00411 and bit scores
58.5, 57.8 and 57.4. The representative scores 40.0 bits, E=1,110 in this same
full-database search space. Across all members, the median is 20.0 bits and
E=1.21e9. Reporting a weak local alignment does not establish homology.

![All 14,167 cluster members against XPO98011.1: E-values and bit scores](../figures/MGYP003663532258_member_score_distributions.png)

Both cluster figures mark the representative with purple vertical lines and
numeric E-value/bit-score labels. The E-value axis shows log10(E); histogram
counts use a logarithmic scale.
Orange marks the three accepted members; the 0.01 cutoff does not truncate the
histogram. Raw scores, coordinates, both coverages and all reported HSPs remain
in the diagnostic output. Code: `plot_cluster_member_scores.py` and
`rescore_sequence_subset.py`; configurations, completion receipts and checksums
are consolidated in `DeepClust_cluster_member_scores_20261112` in
`data/project-evidence.json`. These diagnostics do not replace the fresh,
uniform 896-shard full search.

**A 7,344-member cluster responsible for 734 missed sequences**

The user-selected `Environmental_JGI_Aquatic_Ga0133547_100232134` has the most
missed sequences among the 29 clusters with 1,000–9,999 members: 734 of their
1,441 missed sequences. The same exhaustive member-scoring procedure reports
alignments for all 7,344 members; **735 (10.01%) pass E ≤ 0.01**, and 6,609 do
not. Every previously missed sequence in this cluster is recovered. Counts use
one best local HSP per member; the 735 passing members also have 735 distinct
complete sequences.

| Measurement | Result |
|---|---:|
| Bit score, minimum / median / maximum | 12.7 / 24.6 / 84.3 |
| E-value, minimum / median / maximum | 4.58e-12 / 3.56e7 / 2.55e11 |
| Members with E ≤ 1e-10 | 6 |
| Members with E ≤ 1e-5 | 412 |
| Members with E ≤ 0.001 | 670 |
| Members with E ≤ 0.01 | 735 |
| Representative, bit score / full-space E-value | 37.0 / 11,300 |

![All 7,344 Ga0133547 cluster members against XPO98011.1](../figures/Ga0133547_100232134_member_score_distributions.png)

The representative also fails in the smaller representative-database search
space (E=554, from the earlier diagnostic). Selecting clusters solely by their
representative therefore excludes this group even though hundreds of its
members pass individually. The strongest member,
`Environmental_JGI_Aquatic_Ga0181566_103390281`, scores 84.3 bits, E=4.58e-12,
with 55.7% query coverage and 99.2% subject coverage. Most cluster members still
fail, so expanding the whole cluster without member scoring would add many
sequences above the selected threshold. These query scores alone do not
establish whether the cluster is biologically coherent.

The difference between 735 passing members here and the earlier 734 missed
sequences is `Environmental_JGI_Aquatic_Ga0070749_100897482`: 59.3 bits,
E=0.00103, 44.2% query coverage and 53.7% subject coverage. Its complete sequence
has no exact match in the original full-search hit-sequence cache. This member
is detected by the exhaustive diagnostic but was absent from the original full
result; its specific omission mechanism has not been isolated. No diagnostic
hit was inserted into the full-search output. The fresh uniform farm run
remains separate.

Alignment took 0.95 seconds using eight threads; extraction and plotting are
additional work. The same existing `plot_cluster_member_scores.py` generated
this figure. Configuration, fingerprints, original comparison inputs and
completion receipt are in `DeepClust_Ga0133547_cluster_scores_20261112` within
`data/project-evidence.json`.

**Member-level filtering and the final comparison**

Every one of the 174,305 expanded proteins was searched against XPO98011.1 and
filtered by its own E-value at **0.01**, using the full database's 3,489,288,897,912
residues for statistics. An inherited representative E-value is not a member
alignment score. The filtering search took **18.018 seconds** and retained
**54,316 proteins**. It reproduced every original field for all 54,086 shared
accession hits. DIAMOND's default is 0.001; these searches explicitly use 0.01.

All 68,586 full-search protein sequences were retrieved and compared directly,
without trimming or residue normalization. They contain **55,794 distinct full
sequences**. The expansion and filtered set have no identical-sequence duplicates.

| Sequence-level comparison | Expanded before filtering | After member E <= 0.01 |
|---|---:|---:|
| Candidate sequences | 174,305 | 54,316 |
| Shared with full-search reference | 54,089 | 54,089 |
| Present only on representative/expansion side | 120,216 | 227 |
| Present only in full-search reference | 1,705 | 1,705 |

Recovery of the full-search reference is **96.944%**; **99.582%** of filtered
sequences occur in that reference. No reference sequence already available in
the expanded candidates was lost during filtering. The 1,705 missing sequences
correspond to 2,021 source accessions (316 duplicate copies) and all lie in the
117 unselected clusters. These are operational comparisons, not biological
sensitivity or false-positive rates.

The earlier three accession gaps are exact sequence matches:

| Full-search accession | Identical expanded accession |
|---|---|
| HostAssociated_JGI_Ga0224413_100163554 | HostAssociated_JGI_Ga0187907_101807783 |
| HostAssociated_JGI_Ga0257091_101993541 | HostAssociated_JGI_Ga0187907_103070631 |
| HostAssociated_JGI_Ga0268252_11424142 | HostAssociated_JGI_Ga0209463_11309792 |

All **227 filtered-only sequences exist unchanged in the full BLAST database**.
They span 52 selected clusters and have E-values from **2.01e-18 to 0.00996**
(median 0.000212), and bit scores from 51.2 to 105 (median 58.9). E-value bins
contain 18 at <=1e-10, 53 at >1e-10 to 1e-5, 80 at >1e-5 to 0.001, and 76 at
>0.001 to 0.01. The strongest example, `Environmental_JGI_Aquatic_Ga0209511_10103539`,
has 105 bits, E=2.01e-18 and 92.4% query coverage.

Retrieving these 227 directly from the original BLAST database and rerunning
both seeded and exhaustive alignment with an effectively unrestricted E-value
limit of 1e100 returned **all 227**, with **all sixteen original member-filter
fields identical**. The frozen full-search and member-filter DIAMOND executables
have the same SHA-256. Sensitivity, scoring, threads, target/HSP limits, block
size, index chunks and statistical database size agree. Original logs show the
same query-indexed algorithm that the member filter explicitly selects. The
target population/batching differs. The original full run reported no rows for
these proteins, so it has **no recorded E-values** for them. The controlled
original-shard replays below investigate this omission directly.

**Why the full search omitted significant subset hits**

The 12 November diagnostic first verified that all 227 proteins were absent
from their original 100 source-shard outputs: this was not a merge failure.
Replaying original shard 168 with the frozen DIAMOND 2.2.8 executable and
unchanged search parameters reproduced all 81 original rows exactly.

| Original-shard replay | Reported rows | Missing proteins recovered |
|---|---:|---:|
| Unchanged settings | 81 | 0 of 2 |
| Only gapped prefilter disabled | 81 | 0 of 2 |
| Only adaptive ranking disabled | 83 | 2 of 2 |

The ranking-disabled replay retained all 81 original rows and reproduced all
16 member-filter fields for both additional proteins. These were
`Environmental_JGI_Aquatic_Ga0209511_10103539` (105 bits, E=2.01e-18) and
`Environmental_JGI_Aquatic_Ga0209512_11870921` (61.2 bits, E=7.96e-5).

The complete follow-up replay of **all 100 affected original shards**, adding
only `--no-ranking`, recovered **all 227 of 227 missing proteins**. Every recovered
alignment matched all 16 member-filter fields exactly. All **32,739 original
rows** in those shards were preserved; the replays reported **32,992 rows**, an
increase of 253. This confirms adaptive ranking as the cause of the complete
227-protein discrepancy, rather than an E-value-size error, missing sequences,
or dropped merge rows. The 253 added rows include the 227 investigated proteins
and 26 additional accession hits; the updated sequence comparison below resolves
their redundancy. These are results for the 100 affected shards,
not a rerun of all 896 volumes. Earlier full-versus-representative percentages
remain comparisons to the original full-search output.

At the user's request, the active merged full-search files were updated on
12 November with these 100 replay outputs and the unchanged outputs of the
other 796 shards. The active result now contains **68,839 rows and 68,839 distinct
subject accessions**, including all 227 investigated proteins and the 26 other
new accessions. All 68,586 original rows are preserved. `diamond.tsv`,
`diamond.with_headers.tsv`, `diamond.subject_ids.txt`, `summary.json` and
`timing.tsv` agree; `merge_selection.json` records the exact source selected for
every shard. The previous merged files and their checksums are preserved in
the original full-search evidence archive.
The earlier sequence-deduplicated comparisons use that preserved original
snapshot; their counts have not been relabeled as a new all-volume ranking-disabled
search. The active merge's SHA-256 is recorded in the consolidated evidence.

DIAMOND ranks seed-hit targets by ungapped score, then extends candidate chunks.
Its adaptive stopping rule can terminate processing after an unproductive chunk,
leaving lower-ranked candidates unextended even when their final gapped alignments
would pass the reporting threshold. A small selected database presents a different
candidate population, so those same proteins can reach alignment there.
`--max-target-seqs 0` removes the reporting limit; it does not disable this ranking
heuristic. Adding `--no-ranking` bypasses candidate ranking/chunk termination.
Other seed and alignment filters remain active, so this option does not turn
DIAMOND into an exhaustive all-pairs aligner.

The behavior is documented in the [official advanced options](https://github.com/bbuchfink/diamond/wiki/Advanced-options).
The pinned [v2.2.8 extension source](https://github.com/bbuchfink/diamond/blob/v2.2.8/src/align/extend.cpp)
implements chunk sizing at lines 119-131, termination at 151-159 and the candidate
loop at 296-340. `replay_search_context.py` preserves the original commands,
per-shard receipts and diagnostic outputs; `summarize_search_context.py` verifies
the intended single-option change and compares every original output field.

**Updated comparison after publishing the replay hits**

The revised full-search result has **68,839 accessions representing 56,023 distinct
complete protein sequences**, with **12,816 redundant accession copies**. The 253
added accessions contribute 229 new distinct sequences: the 227 investigated
sequences plus two more. The other 24 additions are redundant copies. Specifically,
23 of the 26 extra accessions match sequences already represented after adding the
227; their remaining three accessions represent two distinct new sequences.

| Exact full-sequence comparison | Representative expansion | After member filtering |
|---|---:|---:|
| Selected sequences | 174,305 | 54,316 |
| Shared with updated full search | 54,316 | 54,316 |
| Only in representative-based results | 119,989 | 0 |
| Only in updated full search | 1,707 | 1,707 |

The filtered workflow now recovers **96.953%** of the updated full-search unique
sequences, and **100%** of its retained sequences occur in that reference. All
1,707 remaining full-only sequences lie outside the expanded candidates: the
previous 1,705 plus two newly recovered sequences. No full-reference sequence
inside the expanded candidates was lost by member filtering.

At the accession level, the intersection is **54,315**, the full-only count is
**14,524**, and the filtered-only count is **one**. That single accession,
`HostAssociated_JGI_Ga0209463_11309792`, is sequence-identical to full-search
accession `HostAssociated_JGI_Ga0268252_11424142`; it is not a missing sequence.
Before filtering, accession-level expansion-only is 119,990. These accession
counts must not replace the sequence counts in the table.

`refresh_merged_comparison.py` validates the original full-sequence cache by its
completion checksum, retrieves all 253 added sequences from their exact physical
BLAST source records, checks titles and lengths, and compares literal complete
strings without normalization. This refreshed comparison covers the current
mixed merge (100 replayed and 796 original shards), not a uniform ranking-disabled
search across all 896 volumes.

**Representative cutoff evaluation**

Tightening the representative cutoff loses genuine full-search sequences while
leaving many extra candidates. For example, 0.005 leaves 108,349 extra candidate
sequences and misses 1,992 reference sequences; 0.001 leaves 82,703 extras and
misses 2,958. At 0.01, 543 selected clusters mix reference hits and other members.
A representative cutoff selects whole clusters and cannot separate their members.
Keep this distinct from the per-member 0.01 filter.

Seeded reruns recover 7 representatives at 0.02, 24 at 0.1, 38 at 1, 53 at 10,
59 at 100, 70 at 1,000, 76 at 5,000, and 77 at 117,000. These are representative
counts, not cluster-member counts. The 117,000 run was checked to recover the
same 77 IDs as the earlier permissive run. A theoretical cutoff admitting all
117 exhaustive alignments would be approximately **1.25e9**, based on rounded
reported scores. Even the seeded diagnostic at 1e20 misses 40 representatives
covering 433 missing member sequences. No practical representative cutoff was
demonstrated to produce full equivalence, and the 227 additional member hits
would still prevent identical lists. Subset diagnostics do not measure how many
whole-database candidates a relaxed threshold would generate.

The representative at the seeded 117,000 boundary is
`Environmental_JGI_Aquatic_Ga0133913_102602585`: 29.3 bits, 25.6% identity,
20.4% query coverage, E=1.17e5 in representative space. Its cluster contributes
two full-search hits. The strongest, `Mgnify_MGYP003333031768`, is a 584-aa protein
with 56.6 bits, E=0.00756, 32.1% identity and 24.3% query coverage. Its query
alignment spans query 36-183 and subject 39-192 and was reproduced exactly.
The full FASTAs and local alignment are under `alignments/`. These query
alignments do not validate the member-to-representative clustering relationship.

`refine_expanded_hits.py` saves both difference lists, complete sequences,
accession aliases and original hit columns. `diagnose_filtered_only_hits.py`
performs the unfiltered diagnostic, and `plot_representative_cutoff_recovery.py`
preserves measured cutoff probes and redraws without repeating searches when
requested. All use external configurations. Evidence is consolidated in
`DeepClust_representative_reliability_20261111`.

The coverage rerun of the identical representative subject set took 451.0 seconds;
the earlier verified expansion took 114.5 seconds. Their sum is 565.5 seconds,
versus 3,498.4 seconds for the full search: an observed 6.19-fold wall-time
difference including queues. Full-search summed worker time was 25.38 times
representative-search worker time, excluding expansion. Different populations,
search spaces and scheduling prevent treating these as intrinsic speed guarantees.

The largest clusters contributing expanded proteins without a direct hit are:

| Cluster representative | Expanded members | Without direct hit |
|---|---:|---:|
| Environmental_JGI_Aquatic_Ga0075110_10060654 | 20,581 | 19,772 |
| Environmental_JGI_Aquatic_Ga0208305_100049054 | 14,839 | 9,385 |
| Environmental_JGI_Aquatic_Ga0114977_1000138624 | 7,562 | 7,559 |
| Mgnify_MGYP000392823660 | 4,722 | 4,533 |
| HostAssociated_JGI_Ga0265301_100056399 | 7,013 | 4,532 |
| Mgnify_MGYP002604014870 | 3,043 | 2,952 |
| AGNOSTOS_HMP_SRS018791-3248_-_184_2133_orf-2\|- | 4,638 | 2,782 |
| Mgnify_MGYP003384272422 | 3,869 | 2,537 |
| Environmental_JGI_Aquatic_Ga0209728_10072382 | 3,528 | 2,330 |
| Environmental_JGI_NON_Aquatic_Ga0310135_000235_21697_23463 | 3,341 | 2,308 |

Expansion is useful for broad candidate collection; direct searching gives
member-specific alignments and reaches accessions outside this Parquet release.
The 14,500-row classification export retains all 16 original DIAMOND fields,
cluster/row-group mappings where present and explicit absence reasons. The full
670-cluster ranking and the calculation script are retained. Evidence and artifact
checksums: `DeepClust_accession_cluster_index_20261111.direct_only_lookup`.

### Short-query seed misses: I_unifasciatus_EVE

The 87-residue I_unifasciatus_EVE query produced 20 representative hits. Expanding all 20 clusters retrieved 2,382 original proteins; exhaustive DIAMOND member scoring accepted 163 at E-value < 10. The independent, uniformly configured 896-shard full search returned 375 proteins and included 161 of those 163. Both searches used DIAMOND 2.2.8; member acceptance and full-search E-values used the same 3,489,288,897,912-residue database size. All coverage columns were retained, with no coverage filter.

| Protein | Measured alignment |
|:--|:--|
| Environmental_JGI_NON_Aquatic_Ga0315856_1756451 | 106 aa; bit score 42.7; E-value 0.31; query coverage 89.7% |
| Environmental_JGI_NON_Aquatic_Ga0456175_150945_1_402 | 134 aa; bit score 41.6; E-value 1.32; query coverage 90.8% |

Exact title lookup located both proteins in their original full-database volumes. Complete amino-acid strings matched the Parquet-derived proteins exactly, excluding missing records, altered sequences and database-size scaling as explanations.

A two-protein diagnostic reproduced the difference: standard ultra-sensitive seeded search returned neither protein, whereas exhaustive `--swipe` recovered both with the scores above. Disabling masking or the gapped filter, relaxing the ungapped thresholds, or selecting either indexed seed algorithm individually did not recover them. Replacing the default seed patterns with the contiguous pattern `--shape-mask 11111` recovered both without changing their scores, E-values or acceptance cutoff. Pattern `1111` also recovered both in this small diagnostic.

The contiguous five-position pattern also recovered both proteins when searching their two complete original BLAST volumes. The respective runs took 68.9 and 137.8 seconds. However, the first shard retained 21 of its 22 original hits and the second retained 20 of its 27 original hits: together the replacement gained the two target proteins but lost eight other original hits. All 41 shared HSP rows were identical. It is therefore not an equivalent replacement for the default search. DIAMOND rejects mixing seven-position and five-position seed weights in one pattern library.

A second complete-shard diagnostic used 60 distinct five-position patterns derived from the default ultra-sensitive patterns by retaining the first five required positions of each. It retained all 49 original hits across the two source shards and recovered the two missing proteins, giving 51 hits; every shared HSP row was unchanged. The two runs took 20.7 and 25.6 minutes. This demonstrates a settings-based recovery without patching in these two volumes, but is not a measured whole-database rerun or a general sensitivity guarantee.

The measured failure is sensitive to seed selection, before final alignment acceptance; it is not repaired simply by disabling ranking. The specific seed/filter interaction has not been instrumented. Recovery in the two complete source shards does not establish complete recovery or runtime across all 896 shards. Custom-seed diagnostic results remain separate from the original full search; they are not patched into it. A new full result requires a uniform rerun if its search settings change. See [DIAMOND 2.2.8 option definitions](https://github.com/bbuchfink/diamond/blob/v2.2.8/src/basic/config.cpp) and the consolidated evidence entry `I_unifasciatus_two_seed_misses_20261120`.

## Profile-HMM searches against the existing BLAST database

`scripts/deepclust/search/search_hmm_shards.py` provides `prepare`, `submit`, `worker` and `merge` modes;
all paths, worker counts and scheduler resources are external in
`config/hmm-shard-search.example.json`. It streams `blastdbcmd -entry all
-outfmt %f` into HMMER `hmmsearch`, retaining no extracted FASTA. The `hmmsearch` mode supports one HMM per streamed run. For a multi-model
library, the `hmmscan` mode uses pressed model indexes and streams each protein
shard once; its statistical search space is the model library.

The November 13 farm test uses Pfam **PF03354.22 / TerL_ATPase**, a 178-position
terminase large-subunit ATPase-domain model downloaded from the official
InterPro API. Its model date is June 23, 2026; this is not a claimed Pfam release
date. The user selected all representatives and the curated gathering cutoff:
**23.7 bits** for both sequence and domain scores (`--cut_ga`). The target is
**1,697,450,317 records in 53 BLAST volumes**, not the all-member database or
Parquet. The model covers one terminase domain family; a hit is not proof of a
complete terminase, and other terminase families may not match this model.

Each task requests eight slots: five HMM search workers plus capacity for its
master, streaming length filter and BLAST producer. All tasks use `-Z 1697450317`, giving sequence and
independent-domain E-values a common whole-database search space. The output
keeps conditional domain E-values explicitly **shard-local**; they must not be
interpreted as whole-database conditional E-values. `domains.tsv` includes
full target/model lengths, alignment coordinates and span-based coverage for
both, without a coverage filter. `hits.tsv` contains per-sequence results.

A completion receipt requires successful BLAST, length-filter and HMMER exits,
HMMER's completion marker, and reconciled counts: original volume records equal
retained plus excluded records; HMMER targets equal retained records. Result
tables, exclusion lists and QC receipts have checksums. The merge waits for all tasks and validates every
receipt and checksum. Source/model and executable fingerprints are frozen;
large BLAST sequence/header files are fingerprinted by size and modification
time, while the volume indexes have SHA-256 checksums. They are not advertised
as full sequence-file content hashes.

The current filter excludes only sequences **longer than 100,000 residues**.
X is allowed, including internal and terminal X; retained sequences are unchanged.
There is no trimming or source-database modification. The complete 53-shard
search was restarted uniformly with this rule; prior search results are not
spliced into it. `excluded.tsv.gz` lists length exclusions only, with accession
and within-volume record OID. Sequence and independent-domain E-values retain
the original representative count as a conservative search space.

Exactly **one representative** exceeds 100,000 residues:
`metaclust_all_UPI000745AC2E`, length **179,598**. This was established by checking
all 53 volume maxima and enumerating all 4,680,446 records of the only volume
exceeding the threshold. Its local sequence matches UniParc exactly (MD5
`85d8ba50f72a8e22e15f8650ee7dfaa6`).

The separate length count covers **19,388,011,922 sequence Parquet rows** using
`scripts/deepclust/audit/count_parquet_lengths.py` and `config/parquet-length-audit.example.json`.
It reads only the configured sequence column, counts original lengths strictly
above the threshold, and checkpoints nonoverlapping row groups. Validated
length checkpoints from the stopped combined audit were retained; X counts
were not imported. These are row counts, not unique sequence counts. The
22.788-billion-record BLAST database is outside this audit. The user cancelled
X counting and listing; their maintained code and configuration were removed.

Both jobs completed successfully on November 13. All **53 HMM shards** searched
**1,697,450,316 representatives** after excluding one overlength record. The
merged output contains **5,204 sequence-hit rows** and **5,023 domain-hit rows**
under their respective GA thresholds. Sequence and domain table counts need
not be equal because their reporting thresholds are applied separately.
The HMM run completed in approximately **12 minutes 47 seconds** from run
preparation. All **19,388,011,922 Parquet rows** were checked: **one row** is
longer than 100,000 residues. This count alone does not identify its accession.
Boundary, checkpoint-resume and merge-validation fixtures passed. An actual BLAST-to-filter-
to-HMMER smoke test retained a short X-containing record, excluded a 100,001-residue
record and recovered the model consensus. See evidence records
`Terminase_HMM_length_filter_20261113` and `DeepClust_length_outliers_20261113`.

The terminase example establishes representative-level search results only.
Member-level validation was not performed for this example. Its completed
representative results and validation receipts remain available in the evidence
record; they must not be described as member-level HMM results.

Sources: [Pfam model](https://www.ebi.ac.uk/interpro/entry/pfam/PF03354/),
[HMM download](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF03354/?annotation=hmm),
[HMMER manual](https://github.com/EddyRivasLab/hmmer/blob/hmmer-3.4/documentation/man/hmmsearch.man.in).

## Recombinase HMM-library scan project

The user requested removal of the recombinase search results after this work.
The representative and member run result tables, intermediates, and job
outputs under `recombinase_hmm_reps_20261113` and
`recombinase_hmm_members_20261114` were deleted. Model libraries, scripts,
run configurations, and documentation were retained. The observations below
are historical; the deleted underlying result tables are no longer available
at their former paths.

The recombinase example uses the supplied `bork.68subfam.hmm.gz`, with SHA-256
`0df151d2e8793ea5e1861221ad8e6180ef618935b2c137e293a25068ddc5e805`.
Local inspection found **68 distinct protein HMMs**, all with GA score cutoffs;
42 also contain TC/NC cutoffs. Model lengths range from **52 to 548 positions**.
Names include `cas1`, `huh_y1`, `huh_y2`, `ser_ce`, `ser_lsr` and `ser_tn`.
The model names and annotations are consistent with the 68-marker framework of
[Khedkar et al. (2022)](https://doi.org/10.1093/nar/gkac163): 42 Pfam profiles,
20 named tyrosine-recombinase subgroups and six additional profiles. The 26
non-Pfam names were checked against SMART; Pfam accessions and descriptions
were read from the supplied HMM headers. This establishes annotation
correspondence, not byte-for-byte identity with a particular public release.
The [model-description directory](https://github.com/NLM-DIR/deepclust-retrieval/tree/main/figures/mgnify)
provides a description and reference for every model, alongside its full-hit
MGnify scaffold-length graph. Descriptions identify families or domains; they
do not establish each hit's biochemical activity or its surrounding MGE type.

HMMER 3.4 `hmmpress` successfully built the `.h3m`, `.h3i`, `.h3f` and `.h3p`
library indexes: 68 names and 42 model accessions. The source, uncompressed
models, indexes, inventory and checksums are under
`${SEARCH_OUTPUT}/model_library/`.
The library and its validation files occupy about **19 MB**.

The completed representative stage streamed **1,697,450,317 records** from 53
physical BLAST shards without an intermediate FASTA. It allowed X and excluded
one sequence longer than 100,000 residues. The validated merged result contains
**1,486,066 protein–model hit rows** from **1,345,465 unique representative IDs**.
Each model's embedded GA values supplied sequence/domain cutoffs. Shard receipts,
checksums and row counts were checked before publishing the merged result.

Unlike `hmmsearch`, `hmmscan` treats the model library as its statistical database.
Its sequence and independent-domain E-values therefore use **68 models**, while
conditional domain E-values use the relevant reported models for each protein.
They must not be described as E-values scaled to 1.697 billion protein targets.
GA acceptance uses model-specific bit scores. Raw hmmscan tables are retained;
normalized tables keep protein accession as `target` and HMM name as `model`,
with model descriptions explicitly labeled.

A synthetic library test generated 68 model-consensus sequences in memory and
streamed them to `hmmscan`: **120 sequence-hit rows and 116 domain-hit rows** in
about **3.3 seconds**. Multiple cross-model hits are expected in this diagnostic.
These are synthetic validation results, not DeepClust scan counts or a runtime
estimate for the complete database. See `Recombinase_HMM_library_20261113` in the
consolidated evidence file.

### Full-cluster member scan after representative completion

A representative hit selects a candidate cluster; it does not establish that
all members match a recombinase model. The library also contains transposase
and other related families. Deduplicate representative IDs across models before
expansion, then test every selected cluster member against the same complete
68-model library, with the original model-specific GA thresholds, `-Z 68`,
X allowed and length above 100,000 excluded.

`plan_hmm_cluster_members.py` supplies four stages. A live census joins unique
hit representatives to the cluster index and sums `NMEMBER`. That is a real
index total, not an extrapolation, but it is not independent sequence-row
validation. Representative IDs absent from that index are checked in Parquet's
cluster-ID column rather than assumed to be singletons. The separate direct
audit counts actual matching Parquet rows and compares each cluster with its
index size, retaining all discrepancies. Counts describe member records before
length filtering, not globally unique accessions or sequence hashes.

A bounded pilot uses the existing streaming extraction and HMM runner:
**cluster-ID index → matching Parquet rows → FASTA pipe → length filter → all
models**. No intermediate sequence file is created. Verify extracted counts,
producer/filter/search exits, HMM completion, model checksums and reproduction
of the selected representative's original scores and E-values. A successful
pilot establishes this route, not a runtime guarantee for every cluster.

The follow-up controller waits for every representative shard and its validated
merge before freezing the final selected cluster set. Partition whole clusters
by indexed member counts while preserving source order to reduce repeated
Parquet reads. Unknown index sizes receive a scheduling weight only; streaming
must establish their actual membership. Workers retain only their assigned hit
rows in memory and stream members directly from Parquet. The final merge checks
that all selected clusters appear exactly once and observed indexed sizes agree.

Use explicit seven-day farm resources and approved concurrency/file counts.
The tested small-library configuration uses serial hmmscan with node-local
model copies. Local pilot and farm-wide timing must be distinguished. The
current runner retains raw HMMER tables, normalized worker tables and merged
hit/domain tables; these repeated result forms contribute to peak and retained
storage. They contain scores, E-values, coordinates and coverage, not protein
FASTA. Retention changes require an explicit choice. File-count permission is
checked before production preparation/submission; a prepared plan is not a
submitted run. Live counts, storage estimates and approval state are recorded
in the consolidated evidence.

### Completed full-cluster results

The validated full-cluster scan covered **1,345,465 selected clusters** and
**259,036,078 member records**, with no length exclusions. All 50 shards completed;
the merge verified shard checksums, disjoint cluster coverage, indexed member
counts and output row counts. Results contain **157,043,207 protein–model hit
rows** and **154,575,125 domain rows**. Member records are not necessarily globally
unique protein IDs, and one protein can match several models. This scan covers
clusters selected by representative hits, not every DeepClust cluster.

The reported hits involve **129,682,742 distinct protein IDs**.
Source counts use retained DeepClust accession labels, with each protein counted
once within its source even when it matches several models.

| Source | Unique protein IDs with hits | Protein–model hit rows |
|---|---:|---:|
| IMG | 88,757,523 | 106,448,203 |
| MGnify | 16,777,998 | 20,936,176 |
| SRC | 15,827,563 | 18,580,392 |
| NR | 4,319,429 | 5,963,721 |
| AGNOSTOS | 1,986,159 | 2,628,005 |
| Metaclust | 1,830,592 | 2,274,439 |
| GPD | 50,777 | 65,124 |
| MERC | 44,935 | 47,227 |
| MGV | 44,425 | 55,584 |
| MetaEuk | 30,602 | 31,265 |
| TOPAZ | 12,731 | 13,063 |
| NovelFams | 8 | 8 |

The [full member score panels](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/recombinase_full_model_score_distributions.png)
use the same 40-bin layout and source colors as the representative plots, with
models ordered by decreasing hit count. Gray histograms show all hit rows;
colored database profiles are scaled separately to each row's peak, and dashed
orange lines show model-specific sequence GA thresholds. The
[database distribution](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/recombinase_full_database_distribution.png)
separates exact unique protein IDs from protein–model hit rows. Both figures use
the validated merged hit table. Source labels describe retained accession labels;
they do not establish IMG/VR membership or deduplicate identical sequences.

### Model overlap and below-GA coverage

The scan retained every reported protein–model hit, not only the best model for
each protein. Model multiplicity counts distinct HMM names per unchanged full
protein accession; repeated rows for the same accession–model pair count once.
It does not collapse identical sequences carrying different accessions.

Of **129,682,742 unique proteins with hits**, **106,666,118 hit exactly one
model** and **23,016,624 hit two or more models**. The histogram below counts
exactly the stated number of distinct models, not at least that number.

| Distinct models hit by one protein | Unique proteins |
|---|---:|
| 68–17 | 0 |
| 16 | 1 |
| 15–13 | 0 |
| 12 | 1 |
| 11 | 1 |
| 10 | 0 |
| 9 | 8 |
| 8 | 5 |
| 7 | 20 |
| 6 | 69 |
| 5 | 20,964 |
| 4 | 767,131 |
| 3 | 2,746,048 |
| 2 | 19,482,376 |
| 1 | 106,666,118 |

The 157,043,207 hit rows contain **144 repeated accession–model rows**;
deduplication leaves **157,043,063 distinct protein–model memberships**.
Summing the histogram reproduces the independently reported unique-protein
total; weighting it by model count reproduces the distinct membership total.
The compressed intersection export excludes all single-model proteins and
contains one row per multi-model protein with its model count and model names.
The complete 1–68 histogram and export provenance are recorded under
`Recombinase_full_model_multiplicity_20261116` in the consolidated evidence.

Both search stages used `--cut_ga`. Hits below a model's sequence GA threshold
were not retained, so the saved histograms cannot be extended below GA simply
by replotting. A relaxed scan must explicitly select new reporting thresholds.
For overlap across the whole library, all 68 models need to participate. Rerunning
only the already selected cluster members would measure relaxed-threshold hits
within that candidate set; it would not recover clusters rejected by the original
representative GA screen. Broader sensitivity requires relaxing the representative
screen as well. Overlap alone does not establish a false positive: related profiles
can recognize the same family, and different domains can match different models.

### Domain separation versus overlapping model hits

All **566 exact two-model pairs** have been checked. Every protein was examined
for the **352 pairs containing at most 20 proteins** (2,010 proteins). For the
**214 more abundant pairs**, a reproducible random sample of **20 proteins per
pair** added 4,280 proteins. Sampling uses a fixed external seed and reservoir
selection without replacement. All reported domains participate; coordinates
are 1-based and inclusive, and repeated/overlapping intervals within each model
are unioned before comparison.

| Coordinate assessment | Rare pairs: all proteins | Abundant pairs: sampled proteins | Combined checked proteins |
|---|---:|---:|---:|
| Aligned regions overlap | 640 | 1,954 | 2,594 |
| Alignments and envelopes disjoint: fusion-compatible | 819 | 1,304 | 2,123 |
| Alignments disjoint but envelopes overlap: boundary-ambiguous | 371 | 524 | 895 |
| Excluded: missing coordinates for at least one model | 180 | 498 | 678 |
| Total checked | 2,010 | 4,280 | 6,290 |

**Proteins without usable coordinates for both models are excluded.** This
leaves 5,612 proteins eligible for region comparison. They are written separately
from the exclusion log. Six abundant pairs yielded fewer than ten usable
coordinate examples among their twenty draws; the pair report shows the actual
denominator. No population-wide classification is inferred from these samples.

The [clustered heatmap](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/hmm_pair_regions_filtered.png)
shows **416 positive-overlap pairs and 2,594 overlapping examined proteins**. Separated,
boundary-ambiguous and missing-coordinate cases do not contribute. Mixed pairs
contribute only their overlapping examined proteins to the numerator. Counts
refer to checked proteins, **not estimated population abundance**. Heatmap color
is the fraction of coordinate-eligible examples with aligned overlap; the lower
triangle prints overlap/eligible counts. Gray cells have no usable observation
or are self comparisons; measured zero overlap has the zero-end color. Both axes
share an average-linkage hierarchical order using Euclidean distances between
overlap profiles. Missing observations are zero-filled only for ordering, not
reported as measured zeros. Clustering is descriptive and depends on sparse
sampling; it is not a phylogeny. The minimum
is one shared aligned residue: **470 retained proteins overlap by only 1–5
residues**, while **1,310** overlap across at least half of the shorter model's
aligned span. Small overlaps are weak evidence for equivalent specificity.

Among proteins with usable coordinates, 115 pairs have only overlap, 83 only
separated regions, 20 only ambiguous boundaries, and 325 have mixed results;
23 pairs have no usable coordinates. These labels describe examined proteins.
For abundant pairs specifically, the corresponding counts are 64 overlap-only,
6 separation-only and 144 mixed.

The [mixed-only clustered heatmap](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/hmm_pair_regions_mixed.png)
shows all **325 mixed pairs**: 181 exhaustively examined rare pairs and 144
sampled abundant pairs. Mixed means at least two coordinate-eligible region
classes within a pair; it does not describe an individual protein. There are
225 pairs with overlap, separation and ambiguous boundaries; 59 with overlap
and separation; 17 with overlap and ambiguous boundaries; and 24 with separation
and ambiguous boundaries but no overlap. The 4,135 usable examples comprise
1,416 overlapping, 1,860 separated and 859 boundary-ambiguous proteins; another
389 selected proteins lack coordinates and are excluded. Of these pairs, 301
have positive overlap and 24 have measured zero overlap. Cells use the same
overlap/usable definition as the full heatmap. Non-mixed pairs are absent from
this separate view; all mixed pairs remain in the full analysis.
 All six separation-only abundant pairs are
have zero overlap in the heatmap:

| Pair | Usable separated examples / random draws |
|---|---:|
| DDE_Tnp_1_7 / rve | 15 / 20 |
| DDE_Tnp_4 / rve | 17 / 20 |
| DEDD_Tnp_IS110 / Transposase_20 | 20 / 20 |
| MobA_MobL / OrfB_IS605 | 20 / 20 |
| Tn7_Tnp_TnsA_N / rve | 19 / 20 |
| Transposase_21 / rve | 18 / 20 |

For contrast, rve / rve_3 and Phage_integrase / Xer each overlapped in all twenty
examined examples. The graph has one connected component of 65 models and three
isolates (Rep_N, Tn7_Tnp_TnsA_N and Transposase_21). Its 416 edges are 20% of the
possible links among those 65 models: connectivity does not mean all-to-all
matching. These are exact-two-model, sampled relationships, not a phylogeny.

For `Environmental_JGI_Aquatic_Ga0209742_101113541`, ser_tn aligns at **2–121**
and rve_3 at **159–216**; envelopes are **1–127** and **157–219**. This is a
clear separated-region example. Among the 102 one-protein pairs, 38 are separated,
32 overlap, 16 have ambiguous boundaries, and 16 lack coordinates. Neither
rarity nor separated domains alone establishes an assembly error or evolutionary
fusion.

An audit of the original 180 missing-coordinate proteins found 186 affected
protein–model hits, all with `reported_domains=0`. They passed the sequence-level
GA cutoff but had no domain reported under the separate domain cutoff. For
example, NR_SCI39347.1 / ser_tn has sequence score 86.4 bits versus GA 77.25,
but its best domain scores 46.9 bits. These are reporting exclusions, not lost
sequence records. Missing coordinates are excluded without a fusion call.

The [protein-level table](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/data/hmm_pair_region_analysis.tsv)
contains only the 5,612 coordinate-eligible records, with aligned/envelope
coordinates and overlap lengths/fractions. A [separate exclusion log](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/data/hmm_pair_region_excluded.tsv)
lists the 678 omitted records. The existing email response includes all 566 pair
summaries. The batch script `scripts/deepclust/hmm/analyze_model_pair_regions.py`
uses `config/hmm-pair-regions.example.json` for paths, population range and sample
limits; verified selection and extraction caches are reusable. Eight tests
passed. Independent coordinate-set calculations reproduced all 6,290 outcomes,
and the plotted fractions, denominators and missing-value masks were checked.

### Model-only trees from all shared proteins

Both trees use all GA-passing protein memberships from the completed full-cluster
scan, including proteins hitting three or more models. Repeated accession/model
rows are collapsed. The count is 129,682,742 distinct protein accessions and
157,043,063 distinct memberships. Singleton hits contribute to model sizes.
Each protein hitting k models contributes to all k(k−1)/2 pairs; these are
membership counts, not sequence-deduplicated proteins. Unlike the coordinate
heatmaps, these trees include separated-domain co-occurrences and do not apply
the sampled fusion/overlap filter.

The distance is **Jaccard distance: 1 − shared / (size A + size B − shared)**.
The [similarity tree](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/hmm_model_similarity_tree.png)
is a maximum spanning tree of Jaccard similarities (equivalently a minimum
spanning tree of these distances). It contains all 68 actual models and 67
links, with no artificial internal nodes. Each link labels Jaccard similarity
and the shared-protein count. Rep_N has no shared proteins with any model;
connecting all models therefore requires one zero-similarity link, shown dashed
and explicitly labeled as arbitrary. That connector does not support a
biological relationship; its endpoint is determined only by deterministic tie
ordering. Layout positions and edge lengths are not distances or ancestry.

The [containment hierarchy](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/hmm_model_containment_tree.png)
requires a strictly larger parent containing at least 90% of the child's hits.
Among qualifying parents, choose highest Jaccard similarity, then higher
containment, smaller parent size and model name to break ties. Strictly increasing
parent size prevents cycles. This produces 18 links and 50 roots: 16 specialized
models under Phage_integrase, DDE_Tnp_1_3 under DDE_Tnp_1, and rve_2 under rve_3.
Every node remains an actual model, including unlinked roots. This is a hit-set
containment hierarchy, not an evolutionary inheritance claim.

The [complete pair table](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/data/hmm_all_model_pair_similarity.tsv)
contains all 2,278 pairs, model sizes, shared/union counts, Jaccard distances and
both directional containment fractions. The maintained renderer is
`scripts/deepclust/plots/plot_hmm_model_trees.py`, using explicit external config.
The C++ overlap counter's `--counts-only` mode retains singleton model sets and
per-model unique totals while omitting the large accession export. Three tree
fixture tests passed; the independent counter fixture verifies duplicate
collapse and singleton retention. The complete recount exactly reproduces all
previous multihit model-set groups and accounts for all 144 duplicate hit rows.

### Farm execution optimization

The installed HMMER 3.4 `hmmscan` distributes profiles in blocks of 1,000.
The 68-model library forms one nonempty block. Threaded mode recreates and joins
worker threads for each protein and reopens the model library. Measurements found
less than one CPU core used per task despite five HMMER threads, with substantial
read/seek and thread-management overhead. Node probes did not show physical-disk
saturation; network-filesystem metadata latency remained possible.

A controlled farm benchmark used 5,000 representative proteins from two volume
prefixes plus 68 model-consensus controls, held in memory. The same inputs,
GA cutoffs and HMMER binary were used in two repeats of each configuration:

| HMMER worker threads | Model location | Mean seconds for 5,068 inputs |
|---:|---|---:|
| 5 | Shared filesystem | 13.28 |
| 0 (serial) | Shared filesystem | 9.91 |
| 5 | Node-local scratch | 7.35 |
| 0 (serial) | Node-local scratch | 3.94 |

Serial execution with node-local models was **3.37 times faster** in this test.
Every case produced identical normalized sequence-hit and domain records:
130 hit rows and 125 domain rows. The sample is not random and includes synthetic
positive controls, so this is not a whole-database runtime estimate.

A second controlled benchmark used 5,000 proteins beginning at an exact accession
checkpoint, plus the same 68 model-consensus controls. Two repeats averaged
25.64 seconds with five threads and shared models, versus 9.57 seconds in serial
mode with local models: **2.68 times faster**. All cases had identical normalized
outputs (121 sequence-hit rows and 117 domain rows). This different speedup
reinforces that throughput depends on the input region. The optimized suffix was initially kept separate. After explicit approval, its
completed results were joined to the original shard prefix at the exact accession
boundary. All 61 hit rows and 51 domain rows in the fully written overlap matched
exactly. The joined shard contains 10,333 hit rows and 9,901 domain rows across
36,243,176 input proteins. Completion receipts preserve both source fingerprints
and the execution-setting differences. The original partial tables and one-time
merge script were removed after validation; the joined result is included in
subsequent status reports and plots.

The optimized runner supports serial HMMER with three allocated slots for
search, filtering and extraction. It verifies and stages only the small model
library in job scratch, then cleans it up; proteins remain streamed without
intermediate FASTA. New long HMM workers use the user-approved seven-day limit
through external configuration. Changing configuration does not extend a running
job. A fresh run must use uniform settings and retain its own provenance.
See `Recombinase_HMM_optimization` in the consolidated evidence.

### Continuing an interrupted shard by accession

`scripts/deepclust/hmm/resume_hmmscan.py` resumes stopped physical-BLAST hmmscan shards from an exact
protein accession. It finds the latest query present in complete rows of both
hit and domain tables, verifies it in the original database, and retains only
queries before that boundary. Original partial files remain unchanged. Repaired
prefix copies and newly generated suffix tables are stored separately.

A small BLAST alias streams directly from the checkpoint accession to the end
of the shard; it does not dump earlier sequences. The boundary query is searched
again to recover potentially buffered model/domain rows. The original HMMER
binary, library, threads, GA thresholds, length filter and statistical database
size remain fixed. Completed prefix and suffix ranges are disjoint, and their
combined counts, exclusions and output checksums are validated before publication.
This procedure applies to hmmscan's independent protein queries, not to hmmsearch.

The timeout controller waits for the original array to end, checks scheduler
accounting, and submits only runtime-limit failures with a seven-day limit.
It refuses active tasks and preserves completed shards. Other failures require
review. The merge waits for continuation jobs and validates all shard receipts.
Original jobs are never cancelled by this procedure.

Farm fixtures on BLAST v4 and v5 deliberately truncated hit and domain tables
at different positions, including partial final lines. Resumed normalized hit
and domain checksums exactly matched uninterrupted scans. Length exclusions on
both sides of the boundary retained their original record IDs, and the original
torn tables remained unchanged. See `Recombinase_HMM_checkpoint_resume` in the
consolidated evidence. BLAST's range handling is documented in the
[NCBI alias-reader source](https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/seqdbalias_8cpp_source.html).

# 3. Retrieval results and how to interpret them

The current cleaned scope is **54,316 unique protein accessions identified by both
search routes**: representatives followed by cluster expansion and member-specific
E ≤ 0.01 filtering, intersected with the fresh uniform 896-shard full DIAMOND
run completed November 12. The full run contains 68,864 subjects, including every
one of these 54,316 accessions; its other 14,548 subjects are excluded here.
No coverage filter or sequence-alias substitution is applied.

**47,095 proteins (86.71%) have full nucleotide records; 7,221 lack full records.**
Of the latter, 7,199 have no recovered nucleotide record and 22 have original GOS
reads only. Counts below are recomputed from saved validated retrieval records
for the shared set, including the nine November 12 IMG/M cache recoveries.
These are protein counts: unknown protein-to-scaffold relationships prevent
counting or deduplicating the missing scaffolds themselves.
The [complete missing-protein list](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/data/missing-scaffolds.tsv.gz)
contains 7,221 rows with accession, provider, unresolved reason and available
record kinds. Original-read-only recoveries remain in that list.

| Source | Shared proteins | With full record | Without full record | Distinct full records |
|:--|--:|--:|--:|--:|
| IMG/M (includes IMG/VR) | 27,429 | 25,342 | 2,087 | 25,100 |
| MGnify | 20,174 | 16,496 | 3,678 | 20,536 |
| AGNOSTOS | 1,472 | 730 | 742 | 724 |
| NR | 1,067 | 1,067 | 0 | 2,062 |
| MGV | 1,418 | 1,418 | 0 | 1,267 |
| GPD | 1,439 | 1,439 | 0 | 1,267 |
| Metaclust | 678 | 589 | 89 | 586 |
| SRC | 625 | 0 | 625 | 0 |
| MetaEuk | 13 | 13 | 0 | 13 |
| TOPAZ | 1 | 1 | 0 | 1 |
| MERC | 0 | 0 | 0 | 0 |
| NovelFams NOVH3AHU | 0 | 0 | 0 | 0 |
| NovelFams NOV2M07A | 0 | 0 | 0 | 0 |
| IMG/VR subset of IMG/M | 4,504 | 4,504 | 0 | 4,360 |

IMG/VR is included in IMG/M and is not added again. Distinct records are counted
by provider, official record ID and sequence checksum; no cross-provider DNA
deduplication is claimed. Multiple proteins can share one scaffold, and one
protein can occur on several scaffolds. This explains why record counts can be
lower or higher than recovered-protein counts. The recovered IMG/VR subset has
**4,360 full original scaffolds for 4,504 proteins**, with no remaining
viral-region-only recovery in this subset.

Record context remains explicit. MGV and GPD counts are complete viral catalogue
records, which do not guarantee host flanks. NR includes complete nucleotide
records whose genomic-versus-transcript context is not classified in this audit.
AGNOSTOS has 724 full records for 730 proteins, plus 22 original GOS reads that
are excluded from the full-record column. MetaEuk and TOPAZ have few records
because only 13 and one proteins, respectively, remain in the cleaned set.

Fix priorities for this scope:

1. **MGnify: 3,678** occurrence-metadata misses. Complete the historical-release
   mapping/parent-contig integration, and keep unresolved release identifiers separate.
2. **IMG/M: 2,087** remain unresolved after the annotation follow-up: 2,082 lack
   verified project/taxon identity and five have no verified online scaffold mapping.
   Renewed authenticated direct requests still found no scaffold mapping; the archived
   GFF fallback is not requested because JGI reports zero staging capacity. Nine of
   the baseline 14 known-taxon mapping gaps now have full contigs in the common cache.
3. **AGNOSTOS: 720** missing original assemblies: HMP 683, Malaspina 21 and OSD 16.
   The additional 22 GOS read recoveries cannot be counted as assembled contigs.
4. **Metaclust: 89** unresolved proteins: 78 assembly-to-contig relationships and
   11 source/protein relationships. No non-FASTA-response error remains in this subset.
5. **SRC: 625** proteins have no official nucleotide-parent relationship. LOGAN
   sequence-search candidates remain separate from original-parent retrieval.

NR, MGV, GPD, MetaEuk, TOPAZ and the exact IMG/VR subset have no missing full
records within this selected scope. MERC and both NovelFams sources have zero
selected proteins; this is not a claim that their general resolvers are complete.

Reproduce with `audit_shared_hit_retrieval.py --config /absolute/config.json`.
The current consolidated evidence entry `Shared_search_hit_retrieval_current_20261112` records
input/receipt checksums, selected provider-state fingerprints, configuration and
the compressed per-protein audit and missing-list checksums. The audit rereads
provider task/contig receipts and checks unresolved IMG entries against the common
permanent mapping and sequence caches. The nine new IMG records passed full
FASTA identity, length, nucleotide alphabet, object-hash and sequence-hash checks.
Other source FASTA bytes were not rehashed. No provider requests or translation
were performed, and this does not establish recovery of every possible occurrence.

## Detailed analysis of the first three unresolved sources

This November 12 analysis uses only the **54,316 shared search hits** above.
It rechecks the unresolved subset against historical mappings, existing source
indexes and current service responses. The original diagnostic analysis did not change production retrieval totals.
The authorized IMG annotation follow-up below subsequently recovered nine
proteins; those results are included in the rebuilt table above. Diagnostic
MGnify candidates remain separate until integrated through the retrieval workflow.
Evidence: `Shared_search_first_three_gap_analysis_20261112` and the follow-up entries.

### MGnify: historical release mapping and cached contig identities

The 3,678 release-metadata misses partition into four disjoint groups:

| Finding | Proteins | Result limitation |
|:--|--:|:--|
| Historical header maps to a validated full contig already cached | 198 | Candidate records are not merged production recoveries |
| Historical header exists; assembly is cached, but its contig identifiers do not match | 419 | No verified original-contig crosswalk |
| Historical header exists; no indexed assembly in the saved cache inventory | 446 | No cached parent established by this inventory |
| No match in the four completed 2019_05 header scans | 2,615 | Historical lookup miss; deletion is not established |

The matching historical headers cover **1,063 proteins and 804 assemblies**;
none of these selected headers failed parsing. This is an exact MGYP lookup,
not a similarity search. The 198 proteins map to **226 complete contigs**, totaling
**3,168,327 nt**. Every matching record was read from cache and checked for the
expected identifier, full indexed length and valid nucleotide alphabet. The
match uses a unique, hyphen-delimited extension of the complete original contig
identifier, not an ordinal inferred from a different assembly.

For example, the original header for `MGYP001024513887` identifies
`ERZ778607.62720`; the cached full record is
`ERZ778607.62720-NODE-62720-length-2395-cov-2.802137`, **2,395 nt**.
All known historical occurrences were matched for **177 proteins**. The other
**21** have at least one validated contig but additional unmatched occurrences.
These are validated recovery candidates, not yet merged production results.

The 419 identifier failures are a different problem. For example,
`MGYP000002360451` points to `ERZ650125.20854`, while the inspected cached assembly
uses `ENA-OVKD...NODE-...` identifiers. The requested original identifier was not
found. Sharing an ERZ accession does not establish a numeric contig crosswalk.
Use the original processed FASTA or an authoritative mapping; do not select the
20,854th record or substitute a sequence-similarity match. MGnify documents the
protein-to-assembly/contig relationships and historical original-header exports
in its [2020 resource paper](https://doi.org/10.1093/nar/gkz1035) and
[current protein metadata documentation](https://docs.mgnify.org/src/docs/mgnify-proteins-parquet-queries.html).

### IMG/M: legacy identifiers and three known projects

The **2,082 unresolved taxon identities** comprise 873 `loc_...` accessions,
546 `JGI...` legacy accessions, 631 other legacy accessions, and 32 accessions
starting with `Ga`. Excluding the `loc_...` IDs, these span **190 distinct project
labels**. The current resolver checks verified common mappings, exact project
aliases and GOLD analysis IDs; it cannot resolve every legacy identifier format.
Thus `taxon_not_in_official_catalogues` is a result of the checked local lookup
routes, not proof that JGI has deleted the protein or project.

Five proteins have compound labels `Ga0004534J46558` or `Ga0006576J49610`.
Their apparent GOLD prefixes exist in the local catalogue, with taxa 3300003306
and 3300003328 respectively. These are **unverified candidate crosswalks**:
the suffix must not simply be stripped and the assignment accepted. Both
candidate projects are metatranscriptomes, so genomic-context claims would also
require care. The other 27 Ga-prefixed proteins belong to `Ga0307245`, which is
absent from the checked local analysis catalogue.

The baseline **14 known-taxon mapping failures** are in three Delaware River/Bay
projects. Their complete assembled FASTAs were already cached. The authorized
November 12 follow-up acquired the two ready matching annotations:

| Project / taxon | Proteins | Matching annotation | Bytes | Current inventory state |
|:--|--:|:--|--:|:--|
| Ga0070751 / 3300007640 | 4 | 78514.assembled.gff | 250,440,692 | Cached and verified |
| Ga0070752 / 3300007345 | 5 | 77440.assembled.gff | 250,453,835 | Cached and verified |
| Ga0075460 / 3300007234 | 5 | 77580.assembled.gff | 301,534,184 | PURGED; not requested—zero JGI staging capacity |

The three annotations total **802,428,711 bytes**. The two ready files
(**500,894,527 bytes**) downloaded and passed their official size/MD5 checks.
Exact requested protein IDs in their GFF attributes mapped **nine proteins to
nine full original contigs**, extracted from the cached FASTAs. Full-record
length, nucleotide alphabet and sequence SHA-256 were checked; no translation
was performed. The nine mappings and sequences were imported into the common
permanent caches and read back successfully. The targeted run took about
38 seconds, including about 15 seconds for requested-ID scanning/extraction.

The remaining **five proteins** have an alternative source in
`77580.assembled.gff` (301,534,184 bytes). This GFF is a fallback, not a
prerequisite for direct IMG mapping. The November 10 authenticated table returned
all five IDs with missing/invalid scaffold identifiers. A fresh request for just
these five initially redirected to browser sign-in. After renewed browser cookies
were imported, the authenticated retry completed with HTTP 200: all five rows still
lacked a valid scaffold. Individual gene pages returned **Cannot find gene** for
each requested identifier. This does not establish absence from the archived GFF.
Evidence: `IMG_five_authenticated_retry_and_GFF_20261112`.
Authenticated JGI checks returned HTTP 200 for tolstoy@nih.gov, but provider
`available_disk_space` was **0** while daily allowance remained 10 TiB. The
restoration capacity gate therefore prevented submission; no accepted request
or tape-waiting claim is made. A repeat check on November 12
confirmed HTTP 200 authentication and the same zero staging capacity. The file ID was absent from retrieved request
history. A direct GFF download returned **HTTP 409**, explicitly
requiring tape restoration first. The fresh inventory still labeled the GFF
PURGED, and the authenticated capacity check still reported zero staging space.
No restoration POST was submitted, no provider request ID exists for this retry,
and the GFF was not downloaded. Browser authentication is separate from this
working Data Portal token.

This follow-up reduces IMG/M unresolved proteins from the frozen audit's 2,096
to **2,087** (2,082 project/taxon gaps plus five unresolved scaffold mappings).
The current provider table and missing-protein list include these nine recoveries.
Evidence and output fingerprints are in `IMG_requested_annotation_followup_20261112`
and `Shared_search_hit_retrieval_current_20261112`.

### AGNOSTOS: original assemblies versus alternative candidates

The **742 proteins without full contigs** comprise 683 HMP, 21 Malaspina,
16 OSD and 22 GOS read-only recoveries. HMP covers **279 samples**:

- **419 proteins across 179 samples** are covered by the older AWS SOAP-assembly
  collection. Existing completed TBLASTN output has candidates for 395 proteins,
  including 114 with a 100%-identity HSP spanning the full query coordinates;
  24 have no candidate. These relationships are not verified original AGNOSTOS
  parents, and the analysis performed no new alignment or translation.
- **264 proteins across 100 samples** are absent from that older collection.
  All 100 samples have preserved HMASM2 file-manifest entries. The manifest proves
  original file names/checksums exist; it does not establish downloadable payloads.
  A fresh probe of the support-published `hmpdcc` object still returns HTTP 403
  `AllAccessDisabled`. The cause of that provider failure remains unknown.
- Newer ENA assembly candidates cover **seven proteins across three samples**:
  SRS011084, SRS017007 and SRS147126. They remain alternative assemblies, not an
  official original-contig crosswalk.

The **16 OSD proteins span 12 samples**. The
[OSD metadata portal](https://data.ocean-sampling-day.org/OSD2014/) still responds,
but the documented assembly host `mb3is.megx.net` fails DNS resolution in the
current environment. The **21 Malaspina proteins span 12 samples**. The
[BioStudies S-BSST457 metadata API](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-BSST457)
responds, but this does not resolve the original AGNOSTOS RAY-Meta contig IDs to
the newer assembly products. The 22 GOS records are original Sanger reads;
they cannot be promoted to assembled contigs by changing a status label.

The 198 validated MGnify candidates and 14 unresolved IMG identifiers are separate
findings; neither changes the completed production retrieval totals above.

## Earlier expanded-input audits

The following paragraphs retain the original, broader expansion scope. They are
not the denominators for the cleaned table above.

The latest IMG-wide export contains **101,363 proteins with full original
scaffolds**. All **8,564 exact IMG/VR members** are included; they must not be
added again. The **8,236 unresolved proteins** are partitioned below. The authorized HMP AWS search
found candidates for 776 of 888 searched proteins, including 215 with a full-query
identical HSP; these are exploratory and do not increase AGNOSTOS official-parent
recovery. No new translation audit was performed.

## Current all-input audit and automated retrieval

The pre-run availability audit joined the explicit 109,599-protein input to verified permanent
relationships, the current scaffold catalogue, and previously validated IMG/M
and exact-ID IMG/VR exports. It deduplicated by full protein accession:
100,163 then had a full original scaffold, three had only viral-region records,
and 9,433 had no recovered nucleotide record. That pre-run checkpoint left 9,436
without full scaffolds; it is superseded by the completed export below. Older
objects were not all rehashed during that availability audit.

The maximum expanded-member count is six proteins per recovered scaffold, tied
across eight scaffolds. For example, Ga0247611_10020100 (taxon 3300028591) is
7,141 nt and links six expanded-member proteins, none a direct representative hit.
The direct search and cluster-expanded membership are different counting units.

`retrieve_img_batch.py --config /absolute/job.json` now combines permanent
mapping reuse, verified prior-export import, indexed project-cache lookup,
batched online mapping, direct full-scaffold downloads, and targeted scans of
cached source FASTAs. It retains all input columns, duplicates and known parent
relationships. Outputs are `protein_to_contig.tsv`, `unresolved.tsv`, and
`full_contigs.fna`, with completion counts and checksums. Paths, input columns,
source settings and concurrency are external configuration. Each protein is
counted recovered when at least one full parent is verified; unresolved additional
occurrences remain explicit. Missing taxon identities or unavailable official
relationships remain unresolved, never guessed. This workflow does not yet
register new tape-restoration requests or select arbitrary source bundles.

The all-input job finished on **November 11**. Its consolidated
export accounts for all **109,599 proteins / 109,721 input rows**: **101,363**
proteins recovered on **98,508 full scaffolds**, **8,006** with no official
taxon/catalogue identity, and **230** without a verified protein-to-scaffold
relationship. These are unresolved identifiers, not 8,236 failed downloads.
All three output checksums were rechecked on November 12. The previous 14 exact
IMG/VR host-context gaps are recovered in this export; seven legacy-name
candidates remain outside the exact-ID count. Evidence:
`Provider_and_entry_point_review_20261112`.

## Latest IMG scaffold-cache completion

The direct-export queue completed on **2026-11-11**: all
**49,404 queued scaffolds** were recovered, totaling **42,271,733 nt**, with
**zero new unavailable records**. Together with 22,656 previously cached
scaffolds, that direct-export checkpoint covered **72,060 of 72,081** requested scaffolds.
The remaining **21** were recovered from original project FASTAs,
completing this scaffold request.
The merged queue FASTA was independently rechecked for its SHA-256, exact unique
IDs, official full lengths and valid nucleotides; all 72,060 positive ID/length
keys are present in the shared sequence catalogue. Older baseline objects were
not all rehashed in this completion audit. This is a scaffold-cache result;
provider-wide protein counts were subsequently reconciled in the completed
all-input export above. Evidence: `IMG_direct10x3_completed_20261111`.

A subsequent selective-failure diagnosis repeated exports for all 21 remaining
records and four successful controls from the same three projects: all 21 still
returned missing FASTA; all four controls returned valid full DNA. Detail pages
checked for one missing and one successful example per project retained their
IDs, original scaffold names, lengths and gene counts. The independent DNA
viewer returned empty sequences for the three missing examples and complete
matching DNA for controls. This establishes a selective IMG metadata/sequence
retrieval inconsistency, not the exact underlying file/index failure. The pinned
IMG/VR catalogue contains none of those 21 exact original-scaffold keys. The Data Portal supplied all three original assembled FASTAs
(2,210,567,051 bytes). Their official sizes and MD5s were verified before caching.
All 21 target records were present under their official original identifiers and
were published in the shared scaffold cache. This verifies their source-assembly
availability despite the selective browser-export failure; its server-side cause
remains unknown. The shared scaffold catalogue now has **77,000** distinct
 taxon/scaffold keys: 72,081 from this request and 4,919 additional records.
Evidence: `IMG_original_project_fasta_recovery_completed_20261111`.

### Lengths of mapped scaffolds

The saved official mapping includes full scaffold length before DNA download.
Across the 72,081 distinct taxon/scaffold pairs, the median is **536 bp**,
interquartile range **361–936 bp**, 99th percentile **3,705 bp**, and full range
**150–1,200,893 bp**; total length is **63,629,320 nt**. Each scaffold is counted
once, regardless of the number of mapped proteins. The
[length-distribution PNG](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/img/IMG_mapped_scaffold_lengths.png)
uses 60 equal-width bins in log(length) and logarithmic axes as requested. The
full length range is retained, including the sparse long-scaffold tail. `plot_img_scaffold_lengths.py` and its external configuration
preserve the calculation; complete bin counts and fingerprints are under
`IMG_mapped_scaffold_length_distribution_20261110` in the project evidence JSON.
This includes pending DNA records; mapping lengths do not establish retrieval.

## Deduplicated IMG protein-level export snapshot

These totals describe the earlier frozen export snapshot, before the completed
all-input export of 101,363 full-scaffold proteins above. They are retained as
dated provenance and are not current unresolved counts.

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

## Original IMG subjects versus expanded members

Of **156 original IMG hit subjects**, **142** have exported full nucleotide
contigs and **14** remain unresolved in the completed all-input export. They
need verified source identities/relationships; older restoration categories
are not used as current diagnoses. These counts are distinct from the
109,599 expanded IMG members and from project-file or cache-entry counts.

Source data remain cached. Retrieval outputs preserve entire nucleotide records;
TBLASTN will use full contigs rather than CDS-only sequences. Protein identifiers
and annotations provide source relationships only; they are not separate search
products. No translation validation is implied by an identifier mapping.

For the expanded set of **109,599 IMG proteins**, the completed export covers
**101,363 with full original scaffolds**. The **8,236 unresolved** inputs comprise
8,006 taxon-identification failures and 230 unverified mappings; assigning them
to file availability or tape restoration before a verified parent is found
would be premature.

## What “retrieved protein” establishes

A provider summary's retrieved-protein count means **at least one valid nucleotide result for that protein**, unless the summary explicitly states stronger completion. It does not prove all possible official occurrences were recovered.

| Provider / route | Occurrence selection and completeness boundary |
|:--|:--|
| NR | Current procedure queries public IPG first and then internal WP relationships, retaining their deduplicated union and all provenance. Earlier production counts used fallback mapping and are not an audited all-occurrence union. Internal mapping is WP-specific; request failures remain incomplete checks. |
| IMG/M | Returns verified locally indexed relations and exact original scaffold links from the configured JGI metadata export. Other projects/versions outside the cache are not searched exhaustively. |
| IMG/VR | Uses all matching entries in the selected release's header index. Legacy/taxon/bin alternatives are labeled; candidate export was explicitly enabled for the recorded batch. |
| MGnify | Completed-release lookup reads all listed occurrences per protein. Analysis queries follow links.next and select the first successful compatible analysis per location; exact ENA fallback preserves the original versioned parent. Partial outcomes retain failed-occurrence diagnostics. The final audit establishes all 56,306 pinned occurrences recovered for 41,343 mapped proteins; it does not cover other releases or the 7,882 absent accessions. |
| AGNOSTOS / MetaEuk / TOPAZ | Exact original source mapping within the selected source assets; success of the supplied parent relation is not a universal cross-database occurrence census. |
| Metaclust | Mixed routes: embedded accession, original source crosswalk and UniParc cross-reference recovery. Enumeration/availability is route-specific; no global exhaustive occurrence guarantee. |
| MGV / GPD | Catalogue protein/genome identifier selects the corresponding complete catalogue record, not every genomic occurrence of an identical protein. |
| NovelFams | The recovered UHGG case follows its exact original gene and parent; remaining source mappings are unresolved. |
| SRC / MERC | No official nucleotide-parent recovery. The authorized alignment trials are candidates and excluded from official successful-protein counts. |

The standard worker's `--limit 0` means all input proteins, not all occurrences in every provider. MGnify's representative-search endpoint is a separate discovery API with a capped single-page result; this workflow's release occurrence lookup does not use it. Counting a completed task or saved FASTA must not substitute for an occurrence-completeness audit.

## Genomic context is part of the result

| Record kind | Recovered evidence and contextual limit |
|:--|:--|
| Full original assembly contigs/scaffolds | IMG/M, whole-scaffold IMG/VR, MetaEuk, TOPAZ and verified original-source routes. Entire source records are retained; an assembled contig is not necessarily a complete chromosome or genome. |
| Full nucleotide records, molecule type not globally audited | NR: 2,556 unique records / 2,921 protein-record links. Accession/version and full length checked. DNA versus RNA/transcript type was not systematically summarized and must not be inferred from the word full. |
| Full processed assembly contigs, molecule type not globally audited | MGnify: 53,374 unique records / 56,306 links (November 9 recovery). Full parent assembly contigs, not CDS windows; this report does not establish that every source assembly is genomic DNA rather than transcript-derived. |
| Complete viral catalogue records | MGV 1,620 and GPD 1,587 unique records. “Complete record” means the whole deposited sequence, not a biologically complete viral genome or full host scaffold. MGV removes host flanks. |
| Viral regions | The November 9 export had 14 exact IMG/VR proteins with viral-region-only context; all have full scaffolds in the completed November 11 IMG export. Original viral-region records remain retained and do not count as extra proteins. |
| Original Sanger reads | AGNOSTOS recovers 133 protein-to-read links. These are full original GOS reads, not assemblies. Its other links are 3,013 source-assembly-contig links and 134 versioned nucleotide-record links after the GTDB repairs. |
| Transcript-derived alignment candidate | MERC LOGAN trial yields a 985-nt same-run candidate; it is not an official parent mapping or genomic-flank recovery. SRC's 1,880-nt candidate is likewise not an exact official parent. |

Metaclust's 1,728 successful protein-record links comprise 1,145 full nucleotide-record links and 583 original-source-scaffold links, deduplicated to 1,678 nucleotide records. Mixed/unspecified record types remain explicit until metadata establish molecule/context. There is no validated universal transcript/genomic split for all retrieved providers; forcing one would create another reporting ambiguity.

# 4. Provider-specific retrieval routes and unresolved problems

## NCBI NR: internal and public identifier routes

All **1,617 requested proteins** were resolved, yielding **2,556 unique complete nucleotide records**. A missing `coded_by` in the original public-only worker had left 514 WP accessions unresolved; it did not prove nucleotide absence.

### Public and historical relationships

All 514 exact accession/versions and amino-acid sequences were validated. Batch IPG, single-accession IPG and direct ELink established official mappings for 484 proteins, linking 1,324 distinct nucleotide accessions. Of these, 1,250 were verified through metadata and 74 through full-FASTA fallback when ESummary lacked an indexed retrievable WGS record.

Single-accession IPG can expose valid INSDC rows from the requested identical-protein group without a row retaining the historical WP name. Requiring that exact WP row would discard valid links. N/A is not a nucleotide accession; transport/schema failures remain distinct from negative lookups.

For the remaining **30**, public IPG/ELink gave no location and NCBI marked the proteins suppressed because they were no longer annotated on a genome. Protein sequences remained available and matched DeepClust. The internal database retained **33 relationships leading to 32 distinct full nucleotide records**, recovering all 30. Suppression of current annotation did not erase those retained historical relationships.

### Working internal route and reusable fallback order

The historical recovery used an older internal link table. IQ is retired and is not used for new mapping. The current code resolves exact protein accessions to GIs in ID, requests protein–nucleotide GI links from GLink, and resolves nucleotide GIs to accessions in ID. A live GLink example succeeded; the complete ID → GLink → ID route still needs end-to-end validation.

Full-record retrieval uses **idfetch/seqfetch with ID2_INTERNAL**, explicit version, FASTA format and single-Bioseq output. An older PUBSEQ_OS configuration failed a bounded probe; the minimal ID2 configuration worked. No connection secrets are included in the repository or report.

The current mapping order is **public IPG first -> ID → GLink → ID -> union of both sources**. Both sources are consulted even when the first succeeds; coded_by and direct ELink evidence are retained as well. Exact nucleotide accession/version is the deduplication key, with every source observation preserved. Sequence acquisition uses direct internal full-record retrieval and public nuccore retrieval if needed, without a persistent NCBI nucleotide sequence cache. Mapping-source errors remain incomplete checks even when some records are recovered. Historical results have not been rerun with GLink.

`scripts/deepclust/providers/ncbi/nr_internal_id.py` accepts explicit inputs, connection-script path, SQL client, sequence-fetch configuration, public metadata cache and outputs. Its optional legacy `--cache` argument is ignored. The legacy connection script is parsed for connection information, never executed. Server/database settings and operational defaults are external.

The former `${NCBI_ID_CACHE}/nucleotides/` cache has been removed. Mapping/retrieval provenance, exact versions, full lengths and nucleotide alphabets remain checked. The historical final table preserves **1,619 original hit rows as 2,923 mapping rows**, reflecting official one-to-many links. Partial successes and explicit unresolved reasons are retained in future runs.

### Three suppressed-protein examples

| Protein accession | Recovered full nucleotide record | Complete length, nt |
|:--|:--|:--|
| WP_147321864.1 | NZ_QTVC01000006.1 | 200,360 |
| WP_152966734.1 | NZ_LGUF01000007.1 | 5,539,694 |
| WP_235702030.1 | NZ_JAGIVO010000061.1 | 2,306 |

The complete suppressed list remains in machine-readable outputs, not this document. These cases do not guarantee a coding-region relationship for every NR accession family; unrelated patent, PDB or Swiss-Prot protein-only records may lack a nucleotide parent.

## IMG/M: current protein-to-scaffold mapping and direct DNA export

IMG retrieval starts from the native gene ID. Metagenome identifiers normally also require the **IMG taxon ID** and an unambiguous source project. A GOLD analysis label (`Ga...`), IMG taxon (`330...`), JGI analysis project and Data Portal file ID are different identifiers. A gene suffix must not be truncated or guessed to manufacture a scaffold ID.

The configured 2026-12-09 JGI protein Parquet export supplies exact native-ID relationships, taxon, original scaffold, coordinates, strand and full length when available. The online batch table is available for unresolved records. [Installed export and configuration](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/img-local-metadata.md). Compatible cached GFF/FNA pairs can also supply that official relationship for requested IDs, without indexing unrelated genes. Exact scaffold headers locate the complete nucleotide record. Gene DNA/CDS-window exports are not full contigs.

For protein IDs and scaffold lengths, use **`scripts/deepclust/retrieval/retrieve_nucleotides.py --mapping-only`**.
This entry point reuses verified mappings, scans the configured export for outstanding IDs, and uses taxon discovery and the configured remote mapper for remaining records. The external IMG configuration supplies
`mapping_batch_size` and `mapping_workers`; each provider window feeds their
product to the worker pool. The known-taxon entry point
`map_img_requested_proteins.py` uses the same mapping implementation. Both reuse
permanent relationships, retain unresolved proteins with reasons, and leave the
browser carts unchanged. Neither downloads nucleotide sequences in this mode.
The earlier individual-page method is described in the appendix.

The online metadata fallback is Expanded Gene List followed by its actual
paginated JSON table. Live tests used batches of 50 with five and ten concurrent
workers. The returned
native ID, taxon, scaffold link and full length are checked; unmappable records
are skipped with reasons. The complete relationship is saved permanently before
retrieval. A metadata relationship does not establish that sequence bytes are
available.

The direct nucleotide route submits exact taxon/scaffold selections to the
full-scaffold export action: ten records per request, three requests in parallel.
It reuses the common cache, validates complete DNA, saves missing-file outcomes,
and uses bounded retries/checkpoints. Cart upload, cart statistics rendering,
cart membership checks and cart cleanup were removed from the implementation.
A project bundle or original assembled FASTA is an independent recovery route,
not a requirement for ordinary direct retrieval. Only requested records are
extracted; no project-wide gene-indexing job is run. No translation is performed.

Project-acquisition entry points enforce this separation: downloading or unpacking
a bundle prepares verified source files; requested-ID extraction is a distinct
step. IMG/VR host recovery uses its official original scaffold ID and taxon
directly. Unavailable sources and missing occurrences remain explicit output rows.
A cached project is not counted as a recovered full contig, and a protein with
one recovered occurrence can still have another unresolved occurrence.

A complete 1,000-scaffold direct-export checkpoint took 181.44 seconds including
validation/cache publication (about 331 scaffolds/minute). Later early intervals
were around 316/minute. These measurements explain the observed throughput;
they are not a guaranteed future service rate. Final queue counts and validation
are recorded in section 3, rather than repeated as minute-by-minute progress.

### Source projects for missing model-selected scaffolds

For the **271 proteins without scaffold lengths** in the ten-model IMG analysis,
exact-ID checks assigned **41 proteins to 10 IMG assembly projects**; 34 of these
project assignments were recovered by a separate 34-ID Gene ID search. The
remaining **230 proteins** have no verified source project: 192 `loc_` IDs, 23
numeric IDs and 15 other named IDs. The authenticated `loc_` search returned an
incomplete Loading page; numeric and named batches returned no exact matches.
These observations do not establish deletion.

The project counts are Ga0005849: **19**; Ga0005848: **7**; Ga0008901: **7**;
Ga0007284: **2**; and Ga0005347, Ga0005349, Ga0005352, Ga0005350, Ga0007285,
Ga0007283: **1 each**. These are counts of requested proteins with missing
scaffolds, not total project proteins or newly recovered nucleotide records.
All ten project identities and descriptions were verified on IMG TaxonDetail;
exact protein/taxon mappings and project metadata are retained in the common
caches. Source links, descriptions and per-protein export fingerprints are in
`IMG_missing_scaffold_projects_20261116` in the consolidated evidence.

### Protein identifier formats across the full IMG dataset

This census covers **all 19,388,011,922 DeepClust sequence-Parquet rows**, selecting
**13,977,237,406 IMG-labelled rows**. It is independent of queries, HMM models and
cluster selections. Counts are source protein rows: duplicate accession strings
or identical amino-acid sequences are not collapsed.

| Native identifier format | Protein rows | % of IMG rows |
|---|---:|---:|
| Ga-prefixed, including extended Ga IDs | 13,493,647,219 | 96.5402 |
| Legacy JGI/J identifiers | 273,392,971 | 1.9560 |
| Other named legacy identifiers | 186,255,287 | 1.3326 |
| Composite Ga/J identifiers | 11,096,807 | 0.0794 |
| loc-prefixed identifiers | 10,790,362 | 0.0772 |
| Numeric IMG identifiers | 2,054,760 | 0.0147 |
| **Total IMG** | **13,977,237,406** | **100.0000** |

The legacy-named, JGI/J and loc groups together contain **470,438,620 rows**;
including composite Ga/J identifiers gives **481,535,427 rows**. These totals
must not be described as distinct accessions, missing scaffolds or deleted genes.
“Legacy” is an identifier-format grouping, not a verified source-release date.

Examples include `Ga0070751_100054427` (Ga),
`JGI12421J11937_101902531` (JGI/J), `LWFCA_00972880` (named legacy), and
`Ga0006571J49611_10824081` (composite Ga/J). The named group also includes ACD,
WWPMV and SL prefixes. The Ga category includes coordinate/extended suffix forms;
this completed project-label census does not separate those from simple Ga IDs.

**Calculation.** `catalogue_deepclust_img.py` reads only the `f0` accession column,
selects `_JGI_` source labels, and removes the DeepClust source prefix (including
Aquatic/NON_Aquatic where present). It counts loc-prefixed rows separately and
aggregates the remaining native project labels. Exact Ga, JGI/J, composite Ga/J
and numeric label patterns then partition those aggregate counts; all remaining
labels form the named group. The categories reconcile exactly to the complete
IMG census. Source identity and the aggregate derivation are retained under
`IMG_full_identifier_format_counts_20261116` in the consolidated evidence.

Identifier format does not determine retrievability. For example,
`LWFCA_00972880` has a verified mapping to `LWFCA_contig00515` (1,403 nt), and
`LWFCAn_00174590` to `LWFCAn_GLO1YSU01EP6I4` (513 nt). These demonstrate valid
legacy relationships; they do not establish mapping coverage for the full census.

### Project metadata and metatranscriptomes

The complete public GOLD export is cached and indexed for project lookup, independently of any hit list. The November 15 export, downloaded November 16, contains **463,255 analysis projects**, **641,388 sequencing projects** and **248,231 IMG-linked taxa**. Private projects are outside this export. Source: [GOLD bulk downloads](https://gold.jgi.doe.gov/downloads).

The full DeepClust Parquet inventory contains **19,209 exact Ga project identifiers**, representing **13,493,647,219 IMG protein rows**. Joining those identifiers to GOLD gives:

| GOLD project type | Distinct projects | DeepClust protein rows |
|---|---:|---:|
| Metagenome Analysis | 9,314 | 11,620,891,881 |
| Metagenome - Single Particle Sort | 4,718 | 2,684,787 |
| Metatranscriptome Analysis | 3,179 | 893,819,888 |
| Metagenome - Cell Enrichment | 1,809 | 17,368,419 |
| Combined Assembly | 153 | 955,941,997 |
| Unclassified | 32 | 2,851,837 |
| Metagenome - Co-Culture | 3 | 83,333 |
| Genome Analysis (Isolate) | 1 | 5,077 |
| **Total exact Ga projects** | **19,209** | **13,493,647,219** |

These are source rows, not unique amino-acid sequences. The counts come from the completed inventory of all 19,388,011,922 Parquet rows; only IMG-labelled records enter this table. This is not a census of all source projects: numeric, loc-only and other legacy identifiers remain outside the exact-project denominator. The 32 unclassified exact projects have no usable type in this GOLD snapshot.

A further **170 composite Ga/J labels** match 170 additional base GOLD projects, all annotated **Metatranscriptome Analysis**, with **11,096,807 protein rows**. These are candidate project associations and are excluded from the exact-ID table. Each requested composite protein must be verified against its unchanged native gene ID and the candidate IMG taxon before its mapping is accepted. Thus 3,179 metatranscriptome projects are directly identified; 170 more are catalogue-supported candidates, not a fully verified extension of that total.

Metatranscriptome analysis describes RNA-derived data. Its assembled contigs provide transcript context rather than equivalent genomic flanking sequence. It does not imply that scaffold records are absent. Length alone cannot identify the source type, and these counts do not establish that all metatranscriptome contigs are shorter.

Global IMG Gene ID search omitted six tested composite-ID proteins. Five already had taxa verified on their exact gene pages; the automatic catalogue fallback verified the sixth without a cached taxon. The normal expanded-table mapper subsequently resolved **all six proteins to five scaffolds**, of **168, 512, 2,322, 3,424 and 4,258 nt**. Two proteins share the 4,258-nt scaffold. This is a lookup-route gap, not evidence that those contigs were deleted. This validation established IDs and lengths; it did not download their sequence bytes.

The single mapping command now checks the indexed project catalogue, validates composite-ID candidates against exact IMG gene/taxon identity, persists verified taxa, and invokes the parallel scaffold mapper. Requests retain the full native gene ID, including the J suffix. Project names and analysis types accompany the cached evidence; metadata-only exports label confirmed metatranscriptome-derived records `transcript_contig`. Authentication failures, ambiguous candidates and unreadable pages remain separate from valid no-match results. Existing cached scaffold relationships remain reusable.

Reproduction uses `compare_img_project_lists.py` and its `project_type_summary` function with the completed DeepClust project-label inventory and the pinned GOLD SQLite catalogue. `download_img_catalogue.py --root IMG_CACHE --refresh` refreshes the two public exports and replaces the index after a successful rebuild. Exact source fingerprints, catalogue receipt, counts and validation evidence are in `IMG_public_catalogue_and_project_types_20261116` in the consolidated evidence file.

### Complete-project length comparison: RNA versus DNA

IMG exposes project-wide statistics without downloading sequence files. The `TaxonDetail` statistics tab gives assembled scaffold count and total bases. The `MetaDetail` action `seqLengthScaffoldDist` gives ten native length intervals and their counts. For the four projects below, these bin counts sum exactly to each project's entire assembled-scaffold count; this comparison is not selected by protein hits.

Two sample labels from the same Joint BioEnergy Institute AR20 study have corresponding RNA and DNA projects:

| Sample | Analysis type | Scaffolds | Mean length, nt | Last bin upper bound, nt |
|---|---|---:|---:|---:|
| AR20-1-R | Metatranscriptome | 263,017 | 600 | 52,515 |
| AR20-3-R | Metatranscriptome | 126,692 | 845 | 61,120 |
| AR20-1-D | Metagenome | 245,855 | 1,421 | 154,096 |
| AR20-3-D | Metagenome | 123,112 | 1,411 | 456,306 |

Mean lengths are lower in both RNA projects: the corresponding DNA/RNA mean ratios are 2.37 for AR20-1 and 1.67 for AR20-3. This describes two sample pairs, not a database-wide effect. The reported lower bin bounds differ (RNA 150 nt; DNA 200 nt), and assembly/protocol differences also affect the comparison.

![Complete project scaffold-length comparison](../figures/img/paired_RNA_DNA_scaffold_lengths.png)

The figure preserves IMG's bins, whose boundaries differ by project. Counts per bin are not comparable density estimates. No median, quantile, fine logarithmic histogram or formal distribution test is reconstructed from these coarse bins. The dashed means use exact totals, not bin midpoints. Per-scaffold lengths or full nucleotide files are needed for a common fine-bin comparison. These results establish metadata availability, not sequence-download completion.

Source pages: [AR20-1-R](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=MetaDetail&page=seqLengthScaffoldDist&taxon_oid=3300003330), [AR20-3-R](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=MetaDetail&page=seqLengthScaffoldDist&taxon_oid=3300003329), [AR20-1-D](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=MetaDetail&page=seqLengthScaffoldDist&taxon_oid=3300002523), [AR20-3-D](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=MetaDetail&page=seqLengthScaffoldDist&taxon_oid=3300002542). An authenticated IMG browser session may be required. The source HTML, exact intervals, counts and fingerprints are retained in the common project-metadata cache and consolidated evidence.

### Original assembled-FASTA recovery for the 21 missing records

All 21 original scaffold names were resolved from current official detail pages
and saved in the permanent scaffold metadata cache. The user authorized three
original assembled nucleotide files through the Data Portal route:

| Project / taxon | Original assembled nucleotide FASTA | Inventory size / state |
|:--|:--|:--|
| Ga0075460 / 3300007234 | `77580.assembled.fna` | 734,031,702 bytes; RESTORED |
| Ga0070752 / 3300007345 | `77440.assembled.fna` | 754,417,983 bytes; RESTORED |
| Ga0070751 / 3300007640 | `78514.assembled.fna` | 722,117,366 bytes; RESTORED |

The total transfer was 2,210,567,051 bytes. Initial requests returned HTTP401
because the saved credentials had expired. Importing a replacement login response
and verifying the expected account restored access. All three files downloaded
and passed official size/MD5 verification; all 21 full records were recovered
in approximately 84 seconds.

For automated credential activation, the detached
`jgi_token_refresh.py --watch --import-response` worker checks the designated
login-response upload at a configured interval, verifies the expected account,
and publishes fresh credentials to the downloader token file. It records the
processed upload digest so restart cannot roll back a refreshed session. Invalid
uploads preserve active credentials. Rejected refresh waits for a replacement
login instead of terminating. Interactive login is still required when JGI
expires the underlying session; stopped retrieval jobs still require resumption.
The implementation passed 11 focused tests. Operational paths and invocation
are documented in the IMG restoration-diagnostics skill reference.

Browser-session renewal was verified by an expired-session response followed by a successful authenticated request after activating replacement Cookie values. A newly saved copied request does **not** update the cookie jar automatically, and a running process retains its old in-memory cookies. Activate the replacement in the private jar, check authenticated page content with a fresh client, then resume the same mappings from the permanent cache. The login URL is https://img.jgi.doe.gov/cgi-bin/mer/main.cgi. JGI Data Portal tokens do not authorize this browser route. Never execute copied cURL text or publish cookies. This activation was a one-time administrative step, not a newly installed automatic importer.



The reusable recovery driver uses the exact inventory file ID/MD5/size and
shared object cache. Direct file GET can fall back to grouped POST ZIP retrieval;
it validates the exact ZIP member and source checksum. It scans only the
requested canonical or officially linked original scaffold IDs, verifies full
length/nucleotide integrity, and publishes recovered records in the common
sequence cache. No annotation bundle, sequence-based substitute, translation,
or all-project gene index is required. Unmatched targets remain explicit.

### Permanent relationships and source reuse

The authoritative mapping database is
`${IMG_CACHE}/protein_contig_mappings.sqlite`.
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
  ${IMG_CACHE}/protein_contig_mappings.sqlite <<'SQL'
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

The persistent cache at `${IMG_CACHE}/` retains project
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

### What the Data Portal catalogue contains

JGI Data Portal searches **file descriptors**, not GFF/FASTA contents. A file document includes its file ID, name, size, checksum, readiness, IMG taxon and analysis-project metadata. API results group files under `organisms[]`, often using JGI analysis-project groups. Search may return other files from the same group, so project/version and file-role matching must still be verified locally.

This index is useful for identifying exact project bundles or GFF/nucleotide files, estimating transfer size, and finding whether each file is on disk or tape. It does not supply a universal protein-to-scaffold lookup. Project/GOLD metadata and file inventory alone do not establish the requested protein-to-scaffold relationship. Dataset pagination, exact taxon/project filters and result limits must be handled before interpreting a missing file as absent.

## IMG/VR: catalogue sequences and original host context

The complete selected **v4.1 release (IMG_VR_2022-12-19_7)** is cached: five source assets total **85,540,445,801 bytes**, including the corrected v4.1 protein FASTA and nucleotide catalogue. An authenticated single-file GET initially returned 404; JGI grouped POST ZIP download succeeded. That 404 was an endpoint failure, not file absence. The nucleotide bytes reused from v4 were verified identical by the official MD5; the corrected v4.1 protein asset was retained.

The protein index contains **220,799,163 FASTA headers / 220,413,380 distinct native gene IDs**. Metadata describe **15,677,623 viral units**; the nucleotide index covers **15,722,824 physical FASTA records**, because a viral unit can contain multiple records. BGZF sequence storage, FAI/GZI and the lookup database add about **50.60 GB** of derived files. No metadata unit is missing from the nucleotide index. Metadata's CDS total differs from actual protein FASTA headers by 3,317; the reason has not been established and the counts are not silently conflated.

IMG/VR members in DeepClust usually carry **IMG/JGI identifiers**, not a separate IMG/VR prefix. Full-database matching found **44,183,272 exact native-ID memberships**, associated with **7,673,734 viral units**. An additional 2,258,417 legacy-name candidates remain a separate class. There are **25,795 exact-ID cases with multiple taxon assignments**; native-ID overlap alone is not proof of globally unambiguous taxon provenance or a release-wide amino-acid validation. These are overlap counts within IMG, not an additional source to add to the full-database census.

For the original search subjects, **33 exact IMG/VR matches** were recovered; three further legacy-name candidates remain labelled. For expanded clusters, **all 8,564 exact-ID proteins now have full original scaffolds**, verified by joining the release membership export to the completed November 11 IMG export. The earlier November 9 snapshot had 8,550 full-scaffold proteins and 14 viral-region-only proteins; those 14 gaps are now closed. The resolver uses whole viral records when they are the source scaffold and checks cached IMG original scaffolds for missing host context. The refreshed cache supplies 16 full host scaffolds covering 19 exact proteins, including 13 newly recovered scaffolds covering 14 previously unresolved proteins.

The broader candidate-inclusive export contains 9,196 proteins (8,564 exact plus 632 legacy candidates), 8,075 viral nucleotide records and 16 supplementary host scaffolds. Candidate exports are opt-in and are not counted as confirmed exact mappings. That November 9 export had 21 full-scaffold gaps: 14 exact and seven legacy cases. The completed IMG export closes all 14 exact gaps; the seven legacy candidates remain unresolved. Original rows and fields are preserved; eight supported extra links expand 174,543 input rows to 174,551 mapping rows. FASTA lengths/checksums were validated.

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

Cache: `${IMG_VR_CACHE}/`. `imgvr_cached_contigs.py` connects protein-membership and nucleotide indexes; the source release, candidate class and full-scaffold limitations accompany every result.

### Source-project access limitations

## MGnify: protein-to-contig links, release differences and retrieval results

### Release provenance: older proteins, current links

We search proteins retained in DeepClust and resolve their original MGYP
accessions against a newer MGnify occurrence inventory. These are different
snapshots; the DeepClust cluster representative is not necessarily a current
MGnify cluster representative.

| Resource | Release / provenance |
|:--|:--|
| MGnify proteins used to construct DeepClust | **2022_05**, with **1,977,479,951 input sequences** listed in DeepClust Supplementary Table 4 |
| Protein-to-contig metadata behind our SQLite index | **2026_07** |
| MGnify protein portal and latest published bulk release | **2026_07**, according to MGnify's resource documentation checked in November 2026 |

[DeepClust Supplementary Table 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03030-z/MediaObjects/41592_2026_3030_MOESM1_ESM.pdf)
provides the MGnify-specific release. The paper's Methods gives a broader
March–April 2022 collection window, slightly inconsistent with the May release
label; the exact MGnify download day is not documented. The
[MGnify 2022_05 README](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2022_05/README.txt)
lists 2,477,479,951 sequences for that published release, 500 million more than
the DeepClust source-table count. The reason for that count discrepancy has not
been established, so the source table does not prove inclusion of every record
in the release. Publication of DeepClust in 2026 does not make its source proteins
2026 data.

The [current MGnify documentation](https://docs.mgnify.org/src/docs/mgnify-proteins.html)
identifies 2026_07 as both the portal and FTP release. Thus the established
comparison is **older protein IDs against current occurrence links**, not an
established lag of our cached release behind the website.

### Indexed historical assembly relationships

The complete indexed table contains **1,809,629,539 protein rows** in **45.41 GB**.
Full reconstructed source content and row count matched. A single post-build
1,000-protein batch recovered every requested entry in **0.0567 seconds**, using
the integer primary key; this is not a cold-cache benchmark. The **7.74 GB**
source archive was removed only after validation. Original assembly lists retain
73,930 `NA` placeholders, which are excluded from returned valid ERZ parents.


The 2022_05 [assembly table](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2022_05/mgy_assemblies.tsv.gz)
contains 1,809,629,539 rows: an unchanged MGYP ID and its semicolon-separated ERZ
assembly list. It provides assembly relationships, not contig IDs or lengths.
Its MD5 is `819a585afddd13f99d5b01bcd0a5e7de`.

The indexed-table procedure stores these two fields in SQLite on VAST, keyed by
protein ID. It retains every original assembly list and verifies complete
source/table content equality before deleting the compressed source. Batch
readers then use the table, with all source URLs and checksums retained for
reacquisition. Historical-only matches are explicitly `assembly_only`; no
contig, length or sequence is inferred. See the [database structure and import
contract](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/mgnify-database-structure.md#historical-protein-to-assembly-table).

### What a missing link means, and what explains it

A missing link means the requested MGYP has **no row in the current local
protein-to-contig link table**. It is different from a known contig with an
invalid length, an unavailable assembly download, or a nucleotide FASTA not yet
cached. Changing a download route cannot repair an absent identifier relationship.

There are two independently observed gaps:

- **Historical metadata gaps.** The 2022_05 README explicitly states that a subset
  of sequences had no associated metadata, including no FL flag, biome or ERZ
  assembly association. For **MGYP000025871056**, the archived 2022 amino-acid
  sequence matches the supplied DeepClust sequence, its header lacks FL, and the
  2019 assembly table supplies **ERZ650754**. This demonstrates a source-metadata
  gap for that accession; it does not assign this cause to every HMM hit.
- **Exact accessions absent from the newer sequence release.** For the original
  sequence-search retrieval set, a complete candidate ID-column scan found all
  **7,882 metadata-missing IDs absent from the 2026_07 sequence Parquet**, with ten
  known-present controls recovered. This establishes a difference in accession
  inventories for that set. It does not establish why MGnify omitted those IDs,
  whether identical amino-acid sequences exist under other IDs, or whether the
  original assemblies remain accessible.

For the new HMM selections, the all-model audit below tests **link-table
membership**, not membership in the separate sequence catalogue. Historical
metadata omission, later reprocessing or catalogue changes are possible
explanations, but their contributions have not been measured for this set.
No provider removal reason has been established for each missing HMM accession.
Use the label **“no contig link in MGnify 2026_07”**, rather than “dead protein.”

The website is not an exhaustive membership test. MGnify's
[Proteins API documentation](https://docs.mgnify.org/src/docs/mgnify-proteins-api.html)
states that detailed records are for current MGnify cluster representatives;
a 302 can identify a replacement representative, while a 404 means no such
representative record. A successful HTML response alone is also not proof of a
protein record. Live checks demonstrate why this distinction matters:

| Accession | Link in local 2026_07 table | Live protein API result |
|:--|:--|:--|
| MGYP000000000481 | Absent | 404, no redirect |
| MGYP000000001643 | Present | 404, no redirect |
| MGYP000000002099 | Present | 404, no redirect |
| MGYP000261684433 | Not part of this local sample; API connectivity control | 200, one occurrence |

Four sampled missing Phage_integrase IDs returned 404; the table shows one.
Both sampled linked IDs also returned 404, while the control returned valid JSON.
This small diagnostic sample is not a population estimate. Earlier checks of
MGYP000000509257, MGYP000000532736 and MGYP000000599094 returned API records with
contig names matching the local mappings and lengths of 866, 1,614 and 2,209 bp.

### Full cluster-member HMM results: all models and unique total

These results use the completed 68-model scan of full members of the selected
DeepClust clusters, with model-specific GA thresholds. They are not a new scan
of every protein in current MGnify or of all DeepClust clusters. A protein can
match several models. Within each model, each MGYP is counted once; the overall
unique total counts it once across all models.

**Across all models: 3,881,811 of 16,777,998 unique MGnify proteins have no contig link (23.14%). 12,896,187 have at least one link.**

| Model | MGnify proteins | With links | Missing links | Missing % |
|:--|--:|--:|--:|--:|
| [Phage_integrase](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 4,939,935 | 3,820,415 | 1,119,520 | 22.66 |
| [rve](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 1,785,610 | 1,415,338 | 370,272 | 20.74 |
| [DDE_Tnp_1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 1,621,200 | 1,285,634 | 335,566 | 20.70 |
| [ser_lsr](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 1,023,022 | 748,730 | 274,292 | 26.81 |
| [rve_3](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 923,932 | 741,416 | 182,516 | 19.75 |
| [Relaxase](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 856,660 | 619,425 | 237,235 | 27.69 |
| [DDE_Tnp_IS66](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 650,414 | 506,273 | 144,141 | 22.16 |
| [Transposase_20](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 641,081 | 502,279 | 138,802 | 21.65 |
| [DEDD_Tnp_IS110](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 639,767 | 494,191 | 145,576 | 22.75 |
| [Transposase_mut](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 624,199 | 487,932 | 136,267 | 21.83 |
| [Int_Tn916](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 533,154 | 396,155 | 136,999 | 25.70 |
| [rve_2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 526,131 | 414,543 | 111,588 | 21.21 |
| [Int_CTnDOT](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 476,451 | 353,075 | 123,376 | 25.89 |
| [DDE_Tnp_1_6](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 421,252 | 325,781 | 95,471 | 22.66 |
| [DDE_Tnp_ISL3](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 412,994 | 317,029 | 95,965 | 23.24 |
| [PDDEXK_2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 386,656 | 281,914 | 104,742 | 27.09 |
| [OrfB_IS605](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 378,600 | 281,479 | 97,121 | 25.65 |
| [Mob_Pre](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 365,130 | 261,641 | 103,489 | 28.34 |
| [MobA_MobL](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 348,922 | 249,289 | 99,633 | 28.55 |
| [huh_y1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 293,206 | 222,009 | 71,197 | 24.28 |
| [DDE_Tnp_IS240](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 286,813 | 230,310 | 56,503 | 19.70 |
| [DDE_3](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 264,405 | 210,147 | 54,258 | 20.52 |
| [Xer](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 257,240 | 209,728 | 47,512 | 18.47 |
| [huh_y2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 206,632 | 161,390 | 45,242 | 21.89 |
| [DDE_Tnp_1_4](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 205,569 | 166,277 | 39,292 | 19.11 |
| [DDE_Tnp_1_3](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 174,046 | 136,842 | 37,204 | 21.38 |
| [ser_ce](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 164,420 | 132,325 | 32,095 | 19.52 |
| [DDE_Tnp_IS1595](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 144,825 | 113,316 | 31,509 | 21.76 |
| [DDE_5](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 143,160 | 111,636 | 31,524 | 22.02 |
| [DDE_Tnp_1_2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 140,083 | 111,126 | 28,957 | 20.67 |
| [cas1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 136,286 | 105,560 | 30,726 | 22.55 |
| [Transposase_31](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 125,640 | 89,709 | 35,931 | 28.60 |
| [DDE_Tnp_4](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 97,449 | 73,123 | 24,326 | 24.96 |
| [DDE_Tnp_Tn3](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 93,549 | 80,213 | 13,336 | 14.26 |
| [ser_tn](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 49,099 | 36,926 | 12,173 | 24.79 |
| [TrwC](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 47,688 | 37,832 | 9,856 | 20.67 |
| [Int_SXT](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 45,620 | 36,977 | 8,643 | 18.95 |
| [DDE_Tnp_ISAZ013](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 44,177 | 35,532 | 8,645 | 19.57 |
| [DDE_Tnp_2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 41,757 | 33,832 | 7,925 | 18.98 |
| [Integron](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 35,907 | 28,541 | 7,366 | 20.51 |
| [Tn7_Tnp_TnsA_N](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 35,393 | 30,462 | 4,931 | 13.93 |
| [Int_P2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 34,615 | 30,081 | 4,534 | 13.10 |
| [DDE_1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 32,482 | 23,997 | 8,485 | 26.12 |
| [Rep_2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 29,710 | 23,122 | 6,588 | 22.17 |
| [DDE_Tnp_1_5](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 28,222 | 23,734 | 4,488 | 15.90 |
| [RitC](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 25,818 | 20,156 | 5,662 | 21.93 |
| [DDE_Tnp_IS1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 25,016 | 18,326 | 6,690 | 26.74 |
| [Rep_1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 22,785 | 17,586 | 5,199 | 22.82 |
| [RitB](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 20,724 | 15,990 | 4,734 | 22.84 |
| [RitA](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 17,361 | 13,469 | 3,892 | 22.42 |
| [DDE_Tnp_1_7](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 15,693 | 11,578 | 4,115 | 26.22 |
| [DDE_2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 15,422 | 11,686 | 3,736 | 24.23 |
| [Viral_Rep](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 15,265 | 10,869 | 4,396 | 28.80 |
| [Phage_GPA](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 14,482 | 10,308 | 4,174 | 28.82 |
| [Cyan](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 12,763 | 10,937 | 1,826 | 14.31 |
| [Int_BPP-1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 9,936 | 8,217 | 1,719 | 17.30 |
| [Transposase_21](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 9,934 | 3,641 | 6,293 | 63.35 |
| [TnpR](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 4,276 | 3,621 | 655 | 15.32 |
| [Int_Brujita](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 3,504 | 2,479 | 1,025 | 29.25 |
| [Myc](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 2,706 | 2,145 | 561 | 20.73 |
| [Arch2](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 2,060 | 1,870 | 190 | 9.22 |
| [Gemini_AL1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 1,369 | 813 | 556 | 40.61 |
| [TnpA](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 1,239 | 947 | 292 | 23.57 |
| [Candidate](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 1,185 | 1,130 | 55 | 4.64 |
| [IntKX](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 714 | 482 | 232 | 32.49 |
| [Arch1](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 567 | 546 | 21 | 3.70 |
| [Int_Des](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 248 | 227 | 21 | 8.47 |
| [Rep_N](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) | 6 | 6 | 0 | 0.00 |

Summing model rows gives **20,936,176 protein–model memberships**, of which **4,771,861 lack links**. Those are overlapping memberships, not unique proteins. The deduplicated total above is the appropriate count of distinct missing MGYP accessions. All 68 models have MGnify hits.


The audit selects MGnify IDs from the checksum-validated merged hit table, merges
model memberships by exact accession, reuses compatible completed lookup outcomes,
and checks remaining proteins with an indexed `EXISTS` lookup in SQLite. It
retrieves no DNA and no scaffold lengths. Per-model selected counts equal linked
plus missing counts; the same reconciliation holds for the deduplicated total.
The source counts and previously completed model results are independent checks.

### Scaffold-length distributions

Full-hit length distributions for **all 68 models** are available in the [MGnify model-length figure directory](https://github.com/NLM-DIR/deepclust-retrieval/tree/main/figures/mgnify). The [single combined PNG](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png) contains 68 full-member panels ordered by selected-protein count, followed by two explicitly labelled representative-only panels. Model links now open that combined image; separate model PNGs have been removed. Saved histogram counts and metadata lookups are unchanged. All returned links had positive scaffold lengths: no links were excluded because of an absent or invalid length.

Each histogram counts a full scaffold **once per linked matching protein**;
a scaffold shared by several selected proteins therefore contributes several
counts. The axes and 60 length bins are logarithmic. These are metadata lengths,
not proof that nucleotide FASTA has been downloaded.

| Model | Proteins with lengths | Protein–scaffold links | Median bp | 99th percentile bp | Maximum bp |
|:--|--:|--:|--:|--:|--:|
| Phage_integrase | 3,820,415 | 6,905,603 | 1,980 | 196,896 | 6,287,658 |
| rve | 1,415,338 | 2,271,776 | 1,374 | 99,213 | 5,297,318 |
| Int_Des | 227 | 246 | 1,440 | 57,944 | 1,448,095 |

The combined figure contains these distributions in panels 1 (Phage_integrase), 2 (rve) and 67 (Int_Des).

All returned links in these three batches had positive lengths. Minimum lengths
were 135, 117 and 508 bp for Phage_integrase, rve and Int_Des, respectively.
The Int_Des scan had 1,460 hit rows across all sources; its 248 MGnify proteins
are the source-specific subset used here.

Completed declining-tail fits: Phage_integrase: slope -1.0540, R² 0.8760, 52 bins; rve: slope -1.1282, R² 0.9608, 47 bins; Int_Des: slope -0.4563, R² 0.6874, 31 bins.


The declining-tail line fits log10(link count per bin) against log10(geometric
bin-centre length), using unweighted ordinary least squares on nonempty bins from
the first maximum-count bin onward. Equations, R² and fit ranges are printed on
the PNGs. These are descriptive fits of histogram counts, not probability-density
exponents or formal power-law tests. The sparse Int_Des tail includes one scaffold
near 1.45 Mb; empty bins remain in the histogram but are excluded from its fit.
Rep_N has only six selected proteins and 37 protein–scaffold links; its five-bin
tail fit is descriptive and does not establish a population-level distribution.

Earlier **representative-only** results remain a separate comparison:

| Model | Selected proteins | With lengths | Missing links | Protein–scaffold links | Median bp |
|:--|--:|--:|--:|--:|--:|
| Phage_integrase | 72,487 | 58,347 | 14,140 | 66,322 | 1,270.5 |
| rve | 22,070 | 18,194 | 3,876 | 19,936 | 1,442 |

The [representative Phage_integrase PNG](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png)
and [representative rve PNG](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/figures/mgnify/all_models_scaffold_lengths.png)
have fitted slopes −0.6441 (R² 0.9853; 55 bins) and −0.6502 (R² 0.9708; 54 bins).
All returned links had positive lengths. Their observed lookup durations were
110.1 and 42.7 seconds; cache conditions were not controlled. The longest scaffold
in the representative Phage_integrase set is **ERZ1948697.18-contig-114**, 6,218,175
bp, linked to eight selected proteins. Its MGYC is **MGYC000051276681**, in
**MGYA00585614**; its direct FASTA endpoint returned the exact requested header.
These older counts must not be added to the full-member results.

### Completed sequence retrieval and historical recovery

The original sequence-search retrieval and its cleaned shared-search subset are
separate from the HMM selections above. For the original **49,225-protein** input,
retrieval recovered **41,343 proteins**, **53,374 distinct full contigs** and
**56,306 official occurrence links**. The occurrence audit found zero missing or
extra keys for the mapped proteins. The other 7,882 IDs are the release misses
described above. Full parent contigs were preserved, not CDS windows.

The occurrence inventory contains 17,558 links across 5,579 pipeline-4.1
assemblies and 38,748 links across 8,167 pipeline-5.0 assemblies. A completed
repair added 47 links and 46 distinct contigs, including all 27 formerly
unresolved processed-assembly cases; these are already included in the totals.
The audit checked official identifiers, available coordinates, full record lengths
and saved sequence hashes. It did not validate translation or globally classify
assemblies as genomic versus transcript-derived. **1,141 historical links lack
a saved pipeline-version field**.

For the 7,882 missing IDs, a verified complete 2019_05 assembly table and four
original-header archives restore relationships for **2,176 proteins**:
**2,444 protein/assembly pairs across 1,467 assemblies**. The other **5,706** IDs
had no match in that table. A recovered assembly relationship alone is not a
recovered full contig; it must lead to the correct original contig namespace.

The **cleaned shared-search subset** has 3,678 metadata misses: 198 proteins with
validated cached full-contig candidates, 419 with incompatible cached contig
identifiers, 446 without indexed source assemblies in the inspected inventory,
and 2,615 without matching historical headers. These candidate results are not
merged production recoveries and are not added to the original retrieval totals.

### Metadata cache, lookup and validation boundaries

The normalized 2026_07 SQLite database on VAST contains **3,710,587,142 scaffold
rows** and **8,548,176,522 distinct protein–scaffold links**, occupying **479.21 GB**.
The `links` table is keyed by `(protein_id, contig_id)` and the `scaffolds` table by
`contig_id`. Scaffold lookup retains the first-observed name, length, assembly and
pipeline description for each scaffold ID; alternative descriptions and assembly
associations are not merged. Its original 19-field schema and reacquisition URL
are preserved in the [database-structure document](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/mgnify-database-structure.md).

For length queries, batch protein-to-contig links are read first; distinct contig
IDs and their multiplicities are then looked up in primary-key order. Counts
preserve every selected protein–contig relationship. Requested tables are held in
memory, and the VAST database is opened read-only. Saved length frequencies allow
redrawing and regression without repeating database queries. Output reconciliation
and the verified copy size do not constitute a whole-database integrity audit.

For DNA retrieval, resolve occurrence-compatible assembly/analysis and pipeline
identifiers. Pipeline 5.0 supports the exact-contig route; pipeline 4.1 can require
the processed assembly FASTA and its persistent index. Use an exact versioned ENA
record when it identifies the same original parent. A newer similar assembly is
not an interchangeable source. Historical metadata recovery uses original IDs
and archived files; it does not infer a parent from a homologous protein.

The [SRC–MGnify comparison](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/reports/src-mgnify-sra-comparison.pdf)
covers the separate pinned assembly-to-SRA inventory. Full source fingerprints,
queries, output checksums, result counts and validation limits are consolidated
in [project-evidence.json](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/data/project-evidence.json).

## Metaclust: accession systems and exact original sources

In the original terminase example (separate from the S_fiordicum follow-up below), the 2,318 requested proteins comprise 1,067 embedded nucleotide accession cases, 588 legacy JGI cases, 530 OM-RGC cases, 112 UniParc cases and 21 other source IDs.

- **Direct nucleotide accessions:** retrieve complete versioned records. Arbitrary numeric identifiers and UniParc UPI IDs must not be sent to nuccore as nucleotide accessions.
- **UniParc:** retrieve official cross-references, validate the supplied amino-acid sequence, then follow GenBank `coded_by`, IPG, or verified BV-BRC mappings. The recorded passes resolved 70 proteins through GenBank/IPG and 25 more through BV-BRC, leaving 17 UPI cases unresolved. Some archived accessions have no current mapping.
- **Legacy JGI:** exact original assembly filenames matter. The audit found 175 unambiguous files across 178 projects, totaling about 121.05 GB.

Many required tape restoration. One old portal redirected to the wrong project; an exact filename search recovered the correct source for 198 proteins. Another source has two different-content files with the same original filename and remains ambiguous.

- **OM-RGC/Tara:** the original 8.346-GB crosswalk was acquired and indexed with 40,154,822 exact ID links. Join OM-RGC to original Tara GeneID, then to the exact full contig in the sample assembly table. The gene nucleotide column is not a full-contig substitute. Not every requested ID was resolved by the initial mapping pass.

The recorded outcome is 1,720 proteins / 1,678 records, with 580 assembly/contig mappings, 17 source mappings and one error unresolved. These are workflow outcomes, not proof of absent DNA. Previously recovered contigs remain cached, including 206 JGI-derived proteins retained through the earlier cleanup. The Metaclust JGI bridge has its own plan/request ledger; main IMG queue activity alone does not establish its progress. Record kind distinguishes genomic DNA from transcripts.

Cache: `${METACLUST_CACHE}/`. JGI sources reuse the persistent full-project IMG cache; already cached Tara metadata/assets are reused across sources. Historical whole-project JGI file inventories are provenance records, not current downloads.

### UniParc follow-up in the S_fiordicum query

The eight remaining UPI cases were investigated beyond RefSeq/EMBL references.
Four resolved through exact WormBase/Ensembl relationships, including historical
WBPS8 annotations; two patent comparison fragments resolved to their cited
viral nucleotide records. Two further source records were accepted by the user
with explicitly retained AA disagreements (one and two substitutions).
Seven proteins have full scaffold or viral genomic context. The PRF case has
its original 7,818-nt L-gene record, not a complete viral genome. No nucleotide
translation or sequence alteration was performed.

The earlier absence of an INSDC cross-reference was a workflow limitation,
not evidence that nucleotide sequence did not exist. Full identifiers and
source evidence are in `S_fiordicum_UPI_investigation_20261120`; the
[query report](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/S_fiordicum_EVE_report.md#nucleotide-retrieval)
contains the eight-record table. Historical and current assembly occurrences
remain separately identified in the common caches.

## AGNOSTOS: source mapping and original-assembly availability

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

### Tara SMAGs metadata and AGNOSTOS IDs

The official [SMAGs v1 catalogue](https://www.genoscope.cns.fr/tara/localdata/data/SMAGs-v1/) provides GFF annotations and full contigs for its 713 listed genomes. Its combined GFF archive is cached intact (570,260,653 bytes); its MD5 matches the publisher's `e1511dc15a843002e7dfd6fc5457386a`. Streaming the 5,602,028,450-byte GFF into SQLite produced 10,207,450 exact mRNA-to-contig relationships in a 1,068,679,168-byte index. These are annotation relationships, not a count of distinct protein sequences. No decompressed GFF is retained.

The AGNOSTOS metadata adapter recognizes `AGNOSTOS_mRNA.TARA_…_assembled_CDS`, preserves that input ID, and queries the exact `mRNA.TARA_…` GFF ID. All returned contig relationships are retained in mapping-only mode. GFF feature coordinates are not full scaffold lengths: lengths remain unknown until a verified full record is available in the sequence cache. The full-record route checks the official contig inventory and requires an exact FASTA identifier. No translation or similarity remapping is performed.

For the separate S_fiordicum_EVE full-hit set, all four previously unresolved AGNOSTOS Tara proteins now have retrieved full original contigs:

| Contig ID | Full length (nt) |
|:--|--:|
| TARA_AON_82_MAG_00304_000000004430 | 3,833 |
| TARA_AON_82_MAG_00316_000000001261 | 2,938 |
| TARA_ARC_108_MAG_00279_000000005415 | 3,423 |
| TARA_ARC_108_MAG_00317_000000006042 | 18,016 |

The first-day nucleotide export now covers 1,960 of 1,978 proteins, including the separately labelled five LOGAN candidates and two accepted source variants; 18 remain unresolved. This does not add recoveries to the older 4,923-protein AGNOSTOS example above. Direct SMAGs-prefixed inputs and generic SAG gene IDs are outside this new AGNOSTOS identifier adapter's supported grammar. If one exact gene maps to multiple contigs, metadata mode preserves the alternatives; the older full-record exporter flags that protein rather than choosing one.

### What is cached from AGNOSTOS

The verified **4,115,594,219-byte original-data archive** contains exactly six compressed tables, with four identifier fields per row: source, sample/genome, contig and gene. It supplied all requested mappings; it contains no nucleotide FASTA. The [published release](https://doi.org/10.6084/m9.figshare.12459056.v24) has **35 files / 295,038,812,044 bytes**. Its README describes protein sequence/cluster databases, HMM profiles, annotations and contextual metadata. All 35 release files have now been downloaded, checksum-verified and inspected, with no errors or unclassified components. Retained metadata, protein headers and text indexes comprise 67 files / 120,694,445,596 bytes. No source nucleotide assemblies were found. The 34 newly downloaded raw files were removed after successful retention; the pre-existing original-data metadata archive was preserved. Therefore the full AGNOSTOS release does not replace source assembly retrieval.

Inspection also recovered **contextual_data.db (806,912 bytes)**, a searchable SQLite database with six tables for OSD, Malaspina, GOS, Tara, HMP and shared contextual fields. Its HMP table has **1,249 rows**, including all **385 requested samples**. Exactly **242** have positive IMG project IDs; the other **143** contain zero placeholders, which must not be requested as project 0. The 242 positive cases are exactly the AWS-listed subset below. The schema provides contextual/sample metadata, not a nucleotide sequence table; it is additional useful metadata beyond the six original gene-mapping files.

### HMP: archived program, available files, unresolved identifiers

The [NIH program page](https://commonfund.nih.gov/hmp) says dedicated Common Fund support ran **2007-2016**, and the program website is maintained as an archive. This does not establish a recent closure date for individual servers. Live tests found the old DRS and Aspera hosts unresolved in DNS, the hmpdcc S3 bucket returning AllAccessDisabled, and portal backends returning 403/404 despite working archive HTML. The S3 example object key was constructed from a published directory and a CFDE filename; its exact placement in that disabled bucket was not verified.

A separate, working [AWS Open Data bucket](https://registry.opendata.aws/human-microbiome-project/), **human-microbiome-project**, contains original SOAP scaffold files under HHS/HMASM/PGAs/ and HHS/HMASM/HMASM/PGAs/. Its complete listings contain files for **242 of 385 requested samples**, covering **888 of 1,470 proteins**, totaling **7,804,998,409 bytes**. Listed sizes and single-part ETags match preserved CFDE MD5s for all 242. The subsequent batch downloaded and MD5-verified all 242 assemblies, converted them into validated BLAST databases, then removed the compressed assembly inputs. The other **143 samples / 582 proteins** are absent from these scaffold inventories, not proven absent from every archive.

The first literal-identifier check used SRS011061.scaffolds.fa.bz2, whose MD5 was verified as fa5942b5669aa360c22c6cf143fde32b. Its 132,010 records use names such as **SRS011061_WUGC_scaffold_8**, whereas AGNOSTOS requests **SRS011061-118** and related identifiers. No literal requested contig IDs matched in this file. The identifier correspondence still needs to be established; no protein recoveries are added from this discovery. The preserved CFDE inventory separately lists 627 original assembly candidates and 1,706 assembly/annotation products. SOAPdenovo originals and later IDBA-UD products must remain distinct.

NCBI retains the HMP [umbrella PRJNA43021](https://www.ncbi.nlm.nih.gov/bioproject/43021), [microbial reference genomes PRJNA28331](https://www.ncbi.nlm.nih.gov/bioproject/28331), and [metagenome projects PRJNA43017](https://www.ncbi.nlm.nih.gov/bioproject/43017), including production PRJNA48479. Microbial isolate genomes, raw reads and later MAGs are different resources. For SRS011061, BioSample SAMN00032498 has sequencing-run records but the tested NCBI Datasets query returned no assembly for that BioSample; this single-sample result is not an all-HMP absence claim. Derived MAGs can use different BioSamples and do not establish original AGNOSTOS parent IDs.

The 143 samples missing from the AWS first-phase inventory all have preserved **[HMASM2 assembly entries](https://www.hmpdacc.org/hmasm2/)**: 143 files / 7,407,004,931 bytes, with file checksums and DRS IDs. HMASM2 uses IDBA-UD; it is distinct from the older SOAP collection. The advertised hmpdcc ssasm_2017 bucket prefix returns HTTP403 AllAccessDisabled, and the DRS hostname fails DNS. A bulk ENA scan using secondary_sample_accession found seven assembly records for four samples; 87 additional records were read-alignment BAMs and were excluded. Working 2025 metaSPAdes alternatives in [PRJEB103269](https://www.ebi.ac.uk/ena/browser/view/PRJEB103269) and [PRJEB103300](https://www.ebi.ac.uk/ena/browser/view/PRJEB103300) are **SRS011084 / ERZ28576781**, **SRS011115 / ERZ28577622**, **SRS017007 / ERZ28579392**, and **SRS147126 / ERZ28598373**.

These four samples cover 19 of the 582 proteins. All four selected files returned readable gzip byte ranges; complete files were not downloaded or checksum-verified. They retain scaffolds of at least 500 nt and are candidate-search inputs, not verified original AGNOSTOS parents. SRS147126 is traceable through its HMP BioSample and ERR1474612 read filenames despite a different study title. No alternative assembly was found for the other 139 samples in this ENA scan. Inspection of 223 public iMicrobe project root indexes did not identify a suitable mirror; this is not a global absence claim.

Further web investigation found a [March 26, 2026 HMP support reply](https://github.com/IGS/portal_client/issues/33#issuecomment-4131271886) saying the portal was retired and access had moved to AWS CLI; [earlier support guidance](https://github.com/IGS/portal_client/issues/30#issuecomment-2576335639) warns that S3 filenames and directories differ from old HTTPS manifests. The Aspera instructions remain readable, but their host returns NXDOMAIN from local, Google and Cloudflare DNS; ascp is installed, and no authentication or transfer was attempted. An exact support-published S3 file also returns AllAccessDisabled. The error establishes disabled access, not a confirmed billing cause. CFDE preserves useful HMP metadata, but its [DRS resolver implementation](https://github.com/MaayanLab/DRC-Portals/blob/840d7f0941f416bfbca0499c6326c989cb9fcd87/drc-portals/app/ga4gh/drs/v1/objects/%5Bobject_id%5D/route.ts) proxies HMP upstream DRS links rather than establishing an independent sequence mirror.

The [GutCyc collection](https://doi.org/10.6084/m9.figshare.c.3283562) has 418 records and covers only SRS011084 among the 143 missing samples. Its 254,354,721-byte ZIP is catalogued under [3478331.v1](https://doi.org/10.6084/m9.figshare.3478331.v1), but the advertised file returns404 EntityNotFound; a second GutCyc file also returns404. No archive members or claimed input/ FASTA were inspected. A third-party 2025 Filecoin preservation claim was found, but no public filename-to-content index or retrievable required assembly was verified. These leads add no sequence recoveries.

The user subsequently authorized protein similarity searches against the AWS HMP assemblies. In the first SRS011061 test, all seven supplied proteins had TBLASTN candidates across ten complete scaffolds (11,164 nt total); one protein had 100% identity over its full 166-aa query. The other best matches were partial or lower-identity alignments. Search time was 0.88 seconds; database construction and full BLAST validation took 8.67 seconds. Parameters: TBLASTN 2.17.0+, genetic code 1, E-value 1e-5, SEG enabled, up to ten subjects per query and eight threads. These are exploratory candidates, not authoritative original-parent recoveries, and do not increase the identifier-based recovery totals.

The validated BLAST database is retained; its compressed source was removed, and no decompressed full assembly FASTA was written. Full matching scaffolds are extracted with blastdbcmd. The all-sample batch completed in 912 seconds: 888 proteins / 242 sample assemblies searched, 776 proteins with candidates, 112 without qualifying hits, and no failed jobs. Of the 776, 215 have at least one full-query 100%-identity HSP; this requires qstart=1, qend=qlen and alignment length=qlen, rather than rounded coverage. All 1,653 distinct sample-scoped full contig records (12,140,502 nt) were extracted and their lengths checked against BLAST.

The database cache totals 10,833,315,568 bytes, with no compressed source assemblies remaining. Another 582 proteins in 143 samples lack a file in the checked AWS scaffold inventories. AGNOSTOS describes 1,249 HMP metagenomes, whereas the AWS assembly README describes 690 quality-control-passing samples from the first sequencing phase; absence from that AWS collection does not mean that a sample was never assembled. The omission reason for each missing sample remains to be established.

### Authorized HMP-to-LOGAN trial

The user authorized an exploratory SRS-to-run-to-LOGAN protein search, separate from identifier-based original-parent recovery. Two proteins were selected: SRS011084-1715 / 601 aa and SRS011115-8398 / 139 aa. Each sample maps through ENA to four single-sample WGS runs; all eight lack LOGAN contig and unitig objects. Expanded checks across **six samples / 16 runs** found no contig objects. Fifteen runs also lacked unitigs; SRR8391862 returned HTTP200 for a **55-byte compressed unitig object that decompresses to zero bytes**. A known-positive LOGAN control was reachable. Therefore **no TBLASTN search was launched**, and there are no alignment/timing results to report. This is a preflight data-availability failure, not a failed protein match or a global HMP/LOGAN census. The generic driver now accepts an explicitly documented --sra-accession while preserving the original protein ID and DB-only cache reuse.

### OSD and Malaspina: resources remain reachable

**OSD: 81 proteins / 43 samples.** The [current data portal](https://data.ocean-sampling-day.org/) and its OSD2014 metadata page return HTTP200; VLIZ preserves contextual metadata and ENA identifiers. [ENA PRJEB8682](https://www.ebi.ac.uk/ena/browser/view/PRJEB8682) currently lists **467 sequencing runs: 150 WGS and 317 amplicon**. Its tested ENA analysis-file inventory returned no rows. The [official legacy assembly guide](https://github.com/MicroB3-IS/osd-analysis/wiki/OSD-assemblies) specifies individual SPAdes assemblies, but its mb3is.megx.net host fails DNS. Tested alternate MPI paths return 404. Metadata/raw-read availability does not establish access to those original contigs.

**Malaspina: 92 proteins / 33 samples.** The [companion data site](https://malaspina-public.gitlab.io/malaspina-deep-ocean-microbiome/page/data/) and [BioStudies S-BSST457](https://www.ebi.ac.uk/biostudies/studies/S-BSST457) API return HTTP200; the latter advertises 14 files including gene collections and 317 MAGs. ENA PRJEB40454 lists two analysis records, including the 58-sample deep-ocean coassembly; PRJEB52452 lists 152 analysis records for the [newer vertical-profile collection](https://pmc.ncbi.nlm.nih.gov/articles/PMC10834958/), with **24 of our 33 sample labels** represented. These record counts are not unique genome or sample counts. AGNOSTOS used the older **116-sample RAY-Meta assemblies**; the later MEGAHIT assemblies/coassemblies are not interchangeable original parents. No original ICM/MP contig crosswalk has yet been established.

Both have live data resources; their unresolved problem is the specific original assembly release and identifier relationship. Next investigate an OSD original-assembly mirror and the original Malaspina RAY-Meta assets. Keep exploratory similarity candidates separate from verified original parents. Evidence, inputs and completion receipts are consolidated in data/project-evidence.json under the AGNOSTOS recovery, release-component, HMP stewardship/LOGAN and OSD/Malaspina records. Persistent cache: ${AGNOSTOS_CACHE}/.

## SRC and MERC: candidate searches versus original parents

The official Plass documentation states that SRC was assembled from 640 soil metagenome samples and MERC from Tara Oceans metatranscriptomes. Both were reduced at 90% identity and 90% coverage. Protein FASTA headers contain SRA identifiers. These are protein-level assemblies: the run identifier does not identify an original assembled nucleotide contig, and a numeric protein suffix must not be treated as a LOGAN contig identifier.

### SRC — Soil Reference Catalog

- Requested: **1,936 proteins from 238 SRA runs**.
- LOGAN availability checks: 205 runs have contigs and unitigs; 29 have unitigs only; 4 have neither. At least one assembly object is available for 234 runs, covering 1,926 requested proteins.
- Missing runs in that check: SRR4028118 (1 protein), SRR4029077 (6), SRR4029078 (1), SRR4029079 (2).
- Protein-to-specific-LOGAN-record mapping requires alignment; run presence alone does not establish it.

An explicitly authorized one-protein test used **SRC_SRR5574344_996606**, 578 amino acids, against same-run LOGAN contigs. It finished in **80.92 seconds**. The best candidate was **SRR5574344_23191**, a full **1,880-nt contig**, with **97.826% identity** across a 414-column alignment covering residues 165–578 (**72%** of the protein). The nucleotide alignment is on the reverse strand, coordinates 1606 to 368. There were 95 significant HSPs on 95 contigs; the highest single-HSP query coverage was 72%. No exact full-length protein match was found.

Timing: acquisition 3.82 s, source hashing 1.04 s, database build 52.85 s, validation/publication 20.35 s, TBLASTN 2.49 s, extraction/reporting 0.34 s. This is a candidate from an independent same-run assembly, not proof of an original SRC nucleotide parent.

A second SRC protein, **SRC_SRR5574344_352795** (404 aa), was processed on
November 12 with the existing script and the same run's cached BLAST database.
The run took **6.17 s**: cache checksum validation 3.45 s, TBLASTN 2.31 s and
contig extraction/reporting 0.39 s. It recovered **63 full candidate contigs**.
The best was **SRR5574344_76579**, **2,401 nt**, with **46.291% identity**, **82%
query coverage**, **298 bits** and E-value **1.51e-92**. The alignment covers
protein residues 42–373 and reverse-strand nucleotide coordinates 1598–588.
No assembly download was required. This is a significant partial match, not an
exact protein match or a verified original parent. Evidence and output hashes:
`SRC_LOGAN_cached_trial_20261112`.

The current ten-process SRC batch uses the user's **union** rule: a protein
qualifies when its own E-value is strictly **< 0.01 in either search**. This gives
**645 proteins**: 625 qualify in the member-refined representative results and
645 in the fresh full DIAMOND results, including **20 full-search-only proteins**.
Their AA sequences were recovered from saved exact-ID sequence exports and
verified source-record caches. LOGAN contigs are available for **634 proteins
across 50 runs**; **11 proteins across five runs** lack contigs.

The original expanded input included **1,311 members without a qualifying hit**;
these are excluded. The initial unfiltered job was stopped, and the subsequent
intersection-only job was superseded by the requested union. Completed nucleotide
databases are reused, while the current candidate search has a fresh request and
selection audit. The script's configuration explicitly records the selection
mode and cutoff. No qualifying protein is excluded merely because the other
search lacks a qualifying hit. The earlier provider table describes its frozen
shared-search scope; it is not the eligibility rule for this broader SRC batch.
This is a launch snapshot, not completed bulk recovery. See
`SRC_LOGAN_union_batch_20261112` and `data/src-logan-selection.tsv`.

A requested single-query retry of **SRC_ERR1700690_515029** (114 aa),
previously without a LOGAN hit at 1e-5, also returned **zero hits at E-value
0.01** with SEG enabled. Its same-run cached database was reused. The retry took
**7.49 s**, including **2.92 s** of TBLASTN. This changes no bulk-search setting;
see `SRC_ERR1700690_515029_cutoff_retry_20261112`.



An additional raw-read reconstruction route is now implemented in
`scripts/deepclust/search/assemble_sra_protein.py`: protein FASTA + SRA run + explicitly supplied genetic
code → **SAUTE_PROT nucleotide assembly candidates**. Official SAUTE 1.3.0
binaries were installed; the real executable reconstructed a synthetic target
with flanking sequence. Three fixture tests passed. **Live SRA access was subsequently validated for
ERR1700690**, but this protein produced no assembly. Complete emitted nucleotide FASTAs and GFA graphs are retained,
with the configured variant cap; unambiguous end extension does not guarantee a
full original contig. This method is separate from official identifier mapping
and LOGAN searches. The wrapper, external settings, provenance and limitations
are documented in `docs/workflow.md`; see `SAUTE_installation_20261112` in the
consolidated evidence and the [NCBI SAUTE documentation](https://github.com/ncbi/SKESA#saute---sequence-assembly-using-target-enrichment)
and [SAUTE paper](https://doi.org/10.1186/s12859-021-04174-9).

The completed **SRC_ERR1700690_515029** trial used genetic code 11 (explicitly
chosen by the user), 16 threads and an initial estimate of 8 billion distinct
k-mers. It read all **101,295,036 mates / 50,647,518 pairs** and finished in
**57m25s**, exit code 0, without repeated Bloom-filter resizing. The automatic
primary/secondary k-mers were 75/27 nt. No reads were clipped. SAUTE found
**24 candidate seeds at 24 target positions**, with no periodic positions or
masked target residues, but reported **Length 0/0 and zero variants**. Both
nucleotide FASTAs and the graph are empty.

Inspection of the matching release source establishes rejection before any seed
started an assembly path. The two pre-start rejection checks concern primary-graph
connectivity and poorly aligned seed ends; the log does not distinguish their
contributions. Final target-coverage filtering cannot explain this zero-length
result. Local seed similarity does not prove the exact target exists in the run.
The next diagnostic would require per-seed rejection counters; no further assembly
was launched. See `SAUTE_SRC_ERR1700690_515029_completed_20261113` in the consolidated
evidence for source-code references, fingerprints and individual timings.

The longest complete contig exported by the completed SRC LOGAN batch is
**SRR5699024_11012 (30,117 nt)**, with matches from 15 SRC proteins. Its lowest
E-value match is **SRC_SRR5699024_4273513**: 23.725% identity, 91% reported query
coverage, E-value 4.24e-22 and 105 bits, on the reverse strand at 24,390–23,143.
This is a homologous-contig candidate, not an exact original-parent mapping.
The supplied 485-symbol protein sequence, including its original terminal stop
symbols, and the complete contig are in `data/src-logan-longest-example/`.
See `SRC_LOGAN_longest_example_20261113` for provenance and the full HSP row.

The SRC union batch subsequently completed all **50 available runs**: **603**
proteins have alignment candidates, **31** were searched without hits, and **11**
lacked LOGAN contig assemblies. It exported **1,513 distinct full contigs**.
The TBLASTN cutoff was 1e-5, separate from the DIAMOND eligibility cutoff of 0.01.
The best-contig E-value distribution counts one saved best HSP per protein
(highest bit score, then lowest E-value, then highest query coverage). It includes
**538 positive reported E-values** and **65 reported zeros**, displayed separately
without an artificial logarithmic floor. Each bar, including reported zeros, is
stacked by the best HSP's native query coverage: <25%, 25–<50%, 50–<75%,
75–<100%, and 100%. Segment heights count proteins in each coverage band;
coverage is not combined across separate HSPs. Total bar heights are unchanged.
Proteins without hits are not assigned an E-value. Per-run search-space sizes
differ. Plot script:
`scripts/deepclust/plots/plot_src_best_contig_evalues.py`; selected data:
`data/src-best-contig-evalues.tsv`; external configuration template:
`config/src-best-contig-evalues.example.json`. Provenance, bin counts and output
fingerprints are in `SRC_LOGAN_best_contig_evalues_20261113`.

![SRC protein best-contig TBLASTN E-value distribution](../figures/SRC_best_contig_evalue_distribution.png)

### MERC — Marine Eukaryotic Reference Catalog

- Requested: **14 proteins from 10 SRA runs**.
- All 10 runs have LOGAN objects: 9 have contigs and unitigs; ERR1711965 has unitigs only.
- The one-protein test used **MERC_ERR1712091_495698**, 108 amino acids.
- Best candidate: **ERR1712091_314941**, a full **985-nt contig**, with **97.170% identity** over 106 of 108 query residues (**98% coverage**). Coordinates 338 to 21, reverse strand.
- Two candidate contigs were recovered. The best match is not an exact full-length match.
- Initial preparation and search took approximately 187 seconds. A repeated cached execution took approximately 4.94 seconds including command startup.

MERC derives from RNA sequencing. Recovering a corresponding transcript assembly does not by itself recover genomic flanking DNA.

### Reusable LOGAN procedure and limits

The shared script `merc_logan_tblastn.py` now accepts either SRC or MERC protein IDs, one protein per invocation. It parses the source run, reuses a validated run-specific BLAST database, or streams the downloaded compressed assembly into `makeblastdb`. After full validation, owned temporary compressed input is deleted; no complete decompressed FASTA is retained. Matching **full contigs** are extracted using `blastdbcmd`.

Cache: `${LOGAN_CACHE}/blast/<SRA>/`.

Inputs, protein ID, cache/output paths and machine-specific paths are explicit parameters. Runtime defaults and pinned source settings reside in external JSON configuration. Two SRC proteins from one run and one MERC protein/run were tested; these results do not establish batch success for all runs. Unitig-only runs need a separately verified unitig retrieval/search path.

## Other source-specific routes

### TOPAZ

Update 2026-11-07: both requested TOPAZ proteins were resolved through the original public OSF data. Exact gene IDs occur in the original annotation of TOPAZ_IOD3_E010, and both amino-acid sequences match the source FAA records. The corresponding full contigs are 7,854 nt and 3,688 nt. Original FNA/FAA files, annotations, identifiers and validation receipts are cached in TOPAZ_cache. Public access and these two exact mappings are verified; a general resolver for arbitrary future TOPAZ accessions remains to be implemented.

### NovelFams: NOVH3AHU and NOV2M07A

The selected metadata assets from [Zenodo record 10242439, v2](https://zenodo.org/records/10242439) are fully downloaded and checksum-verified: **eight files / 3,148,388,377 bytes**. They contain family protein FASTAs, family trees/statistics, taxonomy, functional/habitat predictions, plasmid/phage predictions and pLDDT values. Large HMM and structure bundles were not needed for this metadata request.

NovelFams is a protein-family resource derived from actual nucleotide genomes, MAGs and SAGs, not a Plass-style protein-level assembly. Its Zenodo metadata bundle does not contain the complete original genome/GFF collection. Recovering DNA still requires the original UHGG, GEM, GMGC/GMGB, GTDB or other source assembly and a verified gene-to-contig relationship. The study advertises standardized genome and gene products, but its Downloads page returned HTTP 404 during this audit; no stable global original gene-to-contig export has been verified.

Family FASTA headers preserve source, genome and native gene identifiers. The NOV2M07A archive contains the exact GEM gene `3300013902_6_00463` and its matching protein, but that header does not identify a parent contig. The context API supplies coordinates for some genes while omitting contig names; a genome ID or coding coordinate alone is insufficient.

For NOVH3AHU, the original UHGG v1.0 embedded GFF maps GUT_GENOME254156_00140 to **GUT_GENOME254156_1**, a full **153,351-nt contig**, with an exact annotated-CDS translation. The other requested member belongs to GMGB genome GMBC10.039_862; genome and exact protein are available but the original parent-contig mapping remains unresolved. NOV2M07A's GEM member also remains unresolved. These are provenance gaps, not evidence that nucleotide genomes never existed. No sequence remapping to newer assemblies is used.

Cache: `${NOVELFAMS_CACHE}/`; the immutable download receipt, inventory and original family headers preserve the release and evidence.

### MGV and GPD

MGV: 2,356 requested proteins mapped to 1,620 catalogue records. Its prepared release has an exact membership index covering 11,837,198 proteins and 189,680 viral records.

GPD: 2,283 requested proteins yielded 1,587 full catalogue nucleotide records. The current GPD adapter does not yet have an independently validated all-protein membership index or dedicated global cache.

Both provide viral nucleotide records. A full viral record is not necessarily the full original host scaffold. MGV explicitly removes prophage host flanks; recovering those requires the original assembly and verified scaffold coordinates. Report this scope limitation instead of calling a viral region a complete bacterial contig.

### MetaEuk and Tara coverage

All **29 requested MetaEuk proteins were retrieved on 26 full original Tara contigs**. The source pass completed on 6 November, and current task state confirms completion. The publisher supplies the original 2019_11 Tara eukaryotic target contigs longer than 5 kb in a 3.54-GB compressed file. The exact-ID extraction procedure is validated for this input/release. Protein IDs can contain a reference-protein run accession as well as the actual target-contig run accession, so parsing the first ERR/SRR token is unsafe.

DeepClust lists no separate complete Tara input. Tara-derived proteins enter through MetaEuk, SMAGs and other contributing collections, including verified OM-RGC routes. This establishes representation, not exhaustive coverage of all Tara catalogues or releases. Completeness requires a defined Tara release and an inventory comparison against DeepClust members.

# 5. Data sources, cache architecture and reuse

![Figure 2. Provider routes, reusable metadata/source/sequence caches, and the separately authorized similarity-candidate path.](../figures/provider_cache_scheme.png)

Every observed source group is represented: NR, IMG/M, IMG/VR within IMG,
MGnify, Metaclust, AGNOSTOS, MetaEuk, TOPAZ, MGV, GPD, SRC, MERC, and NovelFams
(NOVH3AHU and NOV2M07A). Tara is reached through contributing sources; it is
not a separate retained source prefix. A metadata catalogue, a protein-parent
mapping, a staged download, and a verified full nucleotide record are different
checkpoints. A cached release can still lack original host scaffolds or exact
historical protein occurrences.

The searchable IMG/GOLD metadata cache contains **249,898 IMG dataset records**. The IMG/GOLD search database has 460,567 GOLD analysis records and 637,738 sequencing-project records in addition to IMG datasets; record classes overlap and are not unique project counts. Full-text search spans 1,348,203 indexed records. Comparing current public IMG project labels with DeepClust found 19,205 of 19,209 direct Ga labels; the four not represented were Ga0006864, Ga0455834, Ga0480442 and Ga0480448. Absence from the current public catalogue does not establish deletion, privacy status or missing nucleotide files.

For compact paths below, the aliases identify configured storage roles. They
are not embedded defaults. Select a fresh output directory for each search;
reuse the provider caches independently of that directory.

```text
C = ${DATA_ROOT}
G = ${SHARED_ROOT}
D = ${SEQUENCE_DATA}
R = ${SEARCH_OUTPUT}/nucleotide_by_db
L = ${LOGAN_WORKSPACE}
```

Nucleotide FASTA retained in a shared cache uses BGZF. IMG project and MGV
catalogue readers translate logical record offsets through a GZI index.
Selected IMG scaffolds are compressed individually. A JGI download accepts
the full private OAuth response as its token file. TOPAZ can restore a named
assembly from the saved OSF inventory. Eviction preserves protein-to-contig
relationships for later retrieval.

| Source and configured cache root | Mapping/source data reused before transfer | Retrieved record and remaining boundary |
|:--|:--|:--|
| NR: public request metadata and run state `R/nr/` | Public IPG first, then internal ID mapping; retain both sets of links. Fetch nucleotide sequences directly from internal ID2, or public nuccore when needed, without a persistent nucleotide sequence cache. | Complete versioned nucleotide records. Deduplicate accession/version while retaining all mapping sources and internal states. Old mappings without the union-policy marker require remapping. |
| IMG/M: `G/IMG_cache/` | Project inventories/aliases in `cache.sqlite`; searchable IMG/GOLD metadata; permanent `protein_contig_mappings.sqlite`; retained source objects and targeted official mappings | Exact full scaffold via the shared sequence cache or direct export (ten scaffolds/request, three requests in parallel). No cart workflow or project-wide gene indexing |
| IMG/VR: `C/IMG_VR_cache/`, with host-context reuse from `G/IMG_cache/` | Release inventories/objects, corrected protein-header membership Parquet, UViG metadata and BGZF nucleotide indexes under `indexes/IMG_VR_2022-12-19_7/` | Exact catalogue records and original host scaffolds when available. Proviral regions, multi-record bins and ambiguous membership remain explicitly distinguished |
| MGnify: `C/MGnify_cache/` | Two-table global SQLite mapping; selected-ID occurrence SQLite; ERZ-to-SRA correspondence; historical metadata/header matches; BGZF assembly files and compressed-offset indexes. Original 2026_07 occurrence Parquet retired locally with schema, provenance and reacquisition URL preserved | Official MGYP occurrence to ERZ/MGYA/contig. Pipeline v5 uses contig requests; v4.1 reuses indexed BGZF processed assemblies. Additional original occurrence fields require reacquiring the pinned release |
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
| IMG metadata/mapping cache: the configured IMG/GOLD metadata SQLite index; `protein_contig_mappings.sqlite`; `scaffolds/metadata/` | Searchable project/environment descriptors and permanent accession/native ID/taxon/scaffold relationships with context, quality, release and evidence; exact official original-scaffold aliases are retained in `scaffolds/metadata/`. These stores are independent of search batches |
| IMG sequence cache: `G/IMG_cache/scaffolds/sequences.sqlite`, `scaffolds/objects/` | Complete verified scaffold FASTA objects, exact taxon/scaffold identity, lengths and checksums; `scaffolds/fasta_not_found.tsv` retains dated explicit missing-file observations |
| IMG/VR indexes: the configured IMG/VR protein-membership index and `indexes/IMG_VR_2022-12-19_7/` | Protein-header membership Parquet and completion receipts; full-release nucleotide BGZF plus FAI/GZI and record metadata. Indexed viral catalogue extraction and IMG parent-context retrieval are separate joins |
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

## Access-layer maintenance review

The [access-layer review](access-layer-review.md) records each provider's current
routing, authentication, metadata, cache and occurrence contract. The principal
implementation gaps are per-contig intermediate-file growth, release-agnostic
consolidated cache lookup, inconsistent cache-hit byte-limit enforcement,
nontransient HTTP retries, and specialized recovery routes not automatically
dispatched by the universal ID-only entry point. These are code-review findings,
not new provider outages or changes to the retrieval totals. The review separates
proposed improvements from the implemented IMG annotation/cache work; no broad
cache migration or new biological validation was performed.

# 6. Validation and scientific interpretation

The December 1 inventory contains 303 test methods across 88 modules. Python unittest discovery loaded 306 cases with no import errors. This was a discovery check. The complete suite was stopped before the cleanup, and no full post-cleanup run was performed. The cleanup removed 149 methods relative to the previous commit, including tests that substituted provider replies, worker output, or scheduler states. Local transport and cache checks exercise the implementation with controlled inputs. Historical fixture counts below describe their original runs.

The checks below separate source identity, sequence integrity, occurrence
completeness and translated-CDS agreement. They retain the actual scope of
historical checks; identifier-based recovery does not silently become a new
translation or amino-acid validation claim.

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

## Operating rules

- Preserve original query/HSP fields, member accessions and AA sequences,
  duplicates, supported multiple parents and unresolved reasons.
- Export whole parent records. Keep transcripts, viral regions, catalogue
  genomes, original reads and genomic scaffolds explicitly distinguished.
- Follow exact original identifiers/releases. Similarity fallback is used only
  when specifically authorized, with candidate evidence kept separate.
- Reuse validated sequence/source caches before transfer. A downloaded file,
  target-ID lookup, extracted record and joined protein export are separate
  completion checkpoints.
- Use explicit input/output/cache paths, source settings, executables and
  resources. Retain source fingerprints, configuration and completion receipts.
- Stop on authentication/schema/integrity failures; retry transient requests
  with configured limits and delays. Never treat HTTP 200 as proof of valid DNA.
- Do not translate or select a genetic code unless that analysis was requested.
  Keep all original nucleotide context for subsequent requested TBLASTN.

# 7. Whole-protein hash comparison and NR classification

This completed analysis is distinct from source nucleotide retrieval. It compares
DeepClust sequence digests with an existing IPG20 index and classifies selected
hashes against a pinned NR snapshot. The exact set definitions below prevent
misreading the NR-outside-input export as NR-minus-DeepClust.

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

The NR output directory is `${NR_COMPARISON_OUTPUT}/`; its representative file is `NR_outside_input.representatives.tsv.gz`. The input export directory is `${HASH_OUTPUT}/results/IPG20_only_not_in_DeepClust/`; its file is `reference_only.sha256.sorted.gz`.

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

## IPG20 provenance and normalization gap

IPG20 is a local label for an existing 20-alphabet reference lookup index derived from an internal Cassandra export. The source was 24 headerless CSV files exported from the internal Cassandra table `ipg_storage.ipg_info`. The saved query selects only `hash`, using token ranges for partitioning; it has no additional biological filter. The upstream database's own eligibility criteria and a dated biological release are not recorded. Conversion receipts record processing times, which do not establish a source release date.

The original conversion manifest explicitly states: **“Input digests copied without rehashing; sequence normalization and alphabet unverified.”** The converter removes the 0x prefix, lowercases hexadecimal text, sorts uniquely and compresses it. It does not inspect or normalize amino-acid sequences. Therefore identical uppercase/terminal-stop/internal-symbol semantics have not been established for IPG. An alphabet=20 index label cannot supply that missing evidence. The earlier wording implying known equivalence is corrected in this edition.

The source contained 1,328,153,134 rows: 1,328,153,131 valid unique digests, three malformed rows quarantined with source filename/row/raw bytes, and zero valid duplicates removed. No malformed digest was padded or repaired. Index content hashes and conversion receipts establish byte/procedural provenance, not sequence-normalization compatibility. The binary digest index SHA-256 is `60ac620c971ba86eee216c1f8221220378ec73217b46a48df0f5d1fbcadc1d68`; its prefix index SHA-256 is `0a554cc9409ef639cfab445ee3a69bc9105d8ab2d1c278cec305ef4a9e6d1dcc`. These are historical verified checksums, not newly rehashed index files in this audit.

## Full DeepClust row coverage

All 19,388,011,922 DeepClust rows have completed A20 digest receipts. The audit reconciled 1,816 contiguous chunks covering all 116,210 row groups, with contiguous source-row offsets and exactly 32 digest bytes per row in every chunk receipt. The sorted-output receipt also records that full input count. The native worker aborts a chunk on an invalid/null/empty sequence; it has no skip or quarantine branch. Thus the completed run has zero rejected or skipped rows, rather than an unreported reject set. The three malformed IPG digest rows above are a separate input-validation issue.

Raw digest chunks were deliberately pruned after completion at the user's request; their per-chunk row counts, byte counts and SHA-256 receipts remain. This coverage audit uses those receipts and code, rather than recalculating all proteins or claiming an independent second full Parquet pass.

## Category multiplicity reconciliation

The saved final mask summary includes all 256 eight-bit mask counts. Grouping each mask by its population count gives:

| Number of categories, including Unclassified | Unique input hashes |
|:--|--:|
| 0: absent from computed NR digest set | 73,838,163 |
| 1 | 713,251,585 |
| 2 | 96,329 |
| 3 | 164 |
| 4–8 | 0 |

Multicategory hashes = 96,329 + 164 = **96,493**. Extra category memberships = 96,329 + 2 x 164 = **96,657**. Total memberships = 713,251,585 + 2 x 96,329 + 3 x 164 = **713,444,735**; distinct matched hashes = 713,251,585 + 96,329 + 164 = **713,348,078**. Thus the two previously reported figures are consistent; the 164 three-category hashes explain the difference. This is a reporting clarification, not a scan-validation failure.

## Meaning of the NR-outside-input export

The implemented export follows the later explicit instruction to report NR hashes not present in the supplied input list, with one accession per hash and category. With D=DeepClust digests, I=imported IPG digests, H=I minus D, it is **N minus H**, equivalently N minus (I minus D). It provides classified NR representatives outside that specific missing-IPG input for downstream inspection. It can contain DeepClust sequences and must not be used as an inventory of sequences absent from DeepClust.

The broader earlier question about NR sequences absent from DeepClust is a different set, **N minus D**, which has not been calculated by this export. Answering it requires a direct membership comparison against D. No alternative set was silently substituted during this audit.

## Unmatched IPG digests: remaining attribution gap

The 73,838,163 digests are absent from D and from N calculated with the stated local normalization. The imported CSVs, text list and binary index contain hashes only, without accessions or protein sequences. There is no supplied reverse map from those hashes to original accessions. SHA-256 itself is not reversible. Tracing them requires the upstream IPG/hash-to-member relationship or an original sequence/accession export, followed by same-record hash validation.

No accession-based sample of these unmatched hashes has yet been investigated. Source/release differences, historical removals and incompatible normalization remain possible explanations, not measured contributions or established causes. In particular, the conversion date is insufficient to infer that a sequence was removed between two biological releases. This is a substantive validation/provenance gap.

## Stop-byte decoder correction: scope of the check

Before the correction, the native parser inspected every character of each normalized sequence and rejected any byte above 127, including 0xFF. A volume completion receipt was published only after both BLAST producers and the native scanner exited successfully and the sequence count equaled the pinned volume metadata. Therefore the 177 successful strict-parser volumes were explicitly byte-checked over their complete sequence streams and could not contain an unhandled 0xFF. They were not merely assumed clean from a sample.

The five failed volumes each stopped at one offending OID. Same-pinned-OID FASTA comparisons proved the decode. Replaying all five from their beginnings with the corrected parser then audited the complete remaining streams, logging every associated accession. The replay found only those same five records and 19 encoded bytes in total. The other 177 volumes did not require a second corrected-parser scan; their old strict-completion evidence is sufficient for this specific byte condition. This establishes the formatter issue's extent in the pinned scan, not a general biological quality assessment of NR.

# 8. Reproducibility, source releases and references

The canonical report source is `docs/project-report.md`, published as
`reports/project_report.pdf`. `data/project-evidence.json` is the single
consolidated numerical evidence file. Every provider/search/hash stage retains
its own input and source scope; a final report-packaging commit is not evidence
that all historical calculations ran from that same code revision.

## Execution versions and reviewed-artifact provenance

The original reviewed artifact (historical, not this current PDF) and its supporting evidence were committed together at **5afed98484273803b0601bea9b7fc8e6d8b143d3**. Their SHA-256 values are:

- Reviewed PDF: `b298f9b38175d287dbc7bb2b03d89917757c8d04f9642f79ec3d69deb93f938f`.
- Reviewed data/project-evidence.json: `b722f2eaa89410737e57eab3848f8e4cd1dd464dc6ff4083d08a1e1241488b7f`.

That is the report-packaging commit, not one source-code commit from which all historical work ran. The project accumulated results from older deployed working trees and successive commits. Full DeepClust hashing code entered the canonical repository at e39b610; reference-only export at febe072; NR classification at 65eafc8; the validated final stop decoder at 8748178; IMG/VR batch retrieval at 22d3039; and MGnify recovery at fe2d75b. Execution source hashes/receipts, where available, are stronger provenance than assigning all stages to the final report commit. A single clean execution commit was not captured for every historical stage; this is a reproducibility limitation, now stated explicitly.

## Artifact manifest and validation limits

The November 8 baseline audit embeds `records.validation_provenance_audit.artifact_manifest`, with **386 artifacts across 19 result groups**. Later IMG retrieval, diagnosis and diagram records are additional evidence; 386 is not a new census of the current repository or cache. It connects the IPG source conversion and index; full-row hashing/set comparison; NR snapshot, input index, taxonomy/scan identities, all 182 volume completion receipts and final TSV; all 53 search shard receipts; cluster expansion; frozen IMG/VR and IMG/M exports; each provider's requested proteins, mappings, FASTA and task summaries; and source retrieval evidence. Paths, file sizes, mtimes, hashes, validation status and known gaps remain explicit. Saved invocation/configuration records are linked where present; execution_parameters.json also contains reusable invocation examples and is not by itself proof that each historical command was executed. No credentials or large sequence files are committed.

The final compressed NR TSV was newly scanned in full for SHA-256:

`c33f656e1444d876e54cc53a046a8af2df541e945950ed22f14d3b50140bfbca`

Its size is 25,035,163,665 bytes. This file checksum is an added integrity check, separate from the production conversion's 494,636,962-row validation. The manifest includes 356 newly computed full-file checksums of selected receipts, inputs, mappings and result exports. Historical binary-IPG checksums and streamed uncompressed-text hash receipts are labeled as historical rather than falsely described as recomputed. Large original Parquet/BLAST source files remain pinned by metadata/fingerprints where full content digests were not acquired. Every configured artifact existed at audit time.

A checksum proves byte identity, not source biological eligibility, molecule type, all-occurrence recovery, or AA-to-CDS correctness. A missing validation claim is retained as a gap rather than converted into a passed check. Runtime audit and manifest locations are recorded in the consolidated evidence file. The reusable audit and manifest scripts take explicit paths/configuration and perform no provider downloads.

## Release identity

The references below include actual source papers and official documentation. A paper supports a source description; the selected file/receipt supports the release actually used. They are not interchangeable.

| Source | Release identity established for this work |
|:--|:--|
| DeepClust | Installed full Parquet and representative BLAST assets, file fingerprints and archive verification; original contributing-source collection March–April 2022. Retrieval package pinned to b406fec8460d8044697c057bcb8c34f63549d98e. |
| IPG20 local index | Internal Cassandra digest export, converted 2026-10-30; upstream biological release and normalization unknown. |
| NR classification / taxonomy | NR metadata timestamp 2026-11-04T04:25:00; taxonomy Last-Modified 2026-11-08 16:30:31 UTC. These are separate from the earlier targeted NR nucleotide-retrieval state. |
| IMG/M | Per-project source file IDs, versions and checksums; no single release covers every retrieved project. Current project catalogue and dated inventories have their own snapshots. |
| IMG/VR | IMG_VR_2022-12-19_7, selected v4.1 assets, source and derived-index receipts. |
| MGnify | DeepClust source labelled 2022_05 in Supplementary Table 4; our occurrence lookup uses 2026_07, also documented for the current portal. Exact download day and source-count discrepancy are unresolved. Sequence retrieval follows the occurrence-compatible analysis/pipeline version. |
| AGNOSTOS | agnostosDB_dbf02445-20200519 original-data archive plus exact original-source assembly identities. |
| Metaclust | Mixed original accession/source routes; OM-RGC v1 crosswalk is pinned separately. A single unified source release was not established for all hits. |
| MGV | MGV_v1.0_2021_07_08. |
| GPD | Selected whole GPD_sequences.fa.gz catalogue, retained URL/cache receipts; a numbered release was not independently established. |
| MetaEuk | Original 2019_11 target contigs, checksum-verified. |
| TOPAZ | Original OSF/EukHeist MAG assets, exact file IDs and source checksum receipts; no numbered global release asserted. |
| NovelFams | Versioned Zenodo record 10242439 and its eight-file inventory, with original family/source IDs. |
| SRC / MERC | Original Plass catalogue identifiers; separate LOGAN run-specific test inputs. No exact original nucleotide-parent release recovered. |

## Papers, documentation and durable output locations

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

The [consolidated supporting evidence](../data/project-evidence.json) contains the full source-count table, completed A20/IPG20 comparison and NR classification results, stop-symbol validation, ranked IMG project descriptors, IMG/VR membership/cache/retrieval records, MGnify recovery links and report validation. Provider procedures and per-source memos remain separate reusable instructions. Installed skills are under `${SKILLS_ROOT}/deepclust-*/`, mirrored in the canonical repository and the earlier LOGAN deployment. Credentials, live caches and multi-terabyte data are excluded from Git.

The consolidated evidence links each result to its configured output directory,
source release, input fingerprints and completion receipts. NR mappings, IMG
cache exports, IMG/VR catalogue versus host-scaffold results, MGnify task outcomes
and server-export diagnostics retain separate provenance. Retrieve exact local
paths from those records; they are not reusable defaults for another search.

# Appendix. Current interfaces and recovery procedures

## Protein-to-scaffold batch query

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
**GeneID, TaxonID, Assembled, Scaffold, ScaffoldLength and ScaffoldDisp**.
The same JSON also includes **GeneName** and **GeneNameDisp**, verified live on
November 13. The mapper now stores these annotations in the common mapping
cache, keyed by taxon and native protein ID, with source and observation history.
The authorized backfill uses five isolated workers, 50 proteins per batch,
five-second request spacing per worker and five-second wave pauses. Empty
taxon responses are skipped and reported; authentication failures pause new
work after successful in-flight batches have been checkpointed. It changes
no scaffold mappings or nucleotide records. See
`IMG_protein_name_cache_backfill_20261113` for the dated progress snapshot. This
avoids one complete protein-detail page per target. Dynamic table session/cache
parameters remain private and must not be hardcoded.

Validate exact requested identities, matching taxon, assembled type, positive
full length and a same-origin link identifying the scaffold. Preserve supported
one-to-many links; do not derive parent IDs from protein suffixes. The result is
an official identifier relationship, not a new amino-acid/translation validation
or a census of every historical occurrence. No full-project gene index is built.

## Direct scaffold export and single inspection links

```text
POST https://img.jgi.doe.gov/cgi-bin/mer/main.cgi
section=ScaffoldCart
export_type=fna-scaffold
_section_ScaffoldCart_exportFasta=Export Data
scaffold_oid=TAXON assembled SCAFFOLD
```

Repeat the last field for up to ten records. The direct route reads no browser
cart. A complete browser GET URL can use the same URL-encoded fields. The current
response is HTML containing FASTA; the downloader saves validated plain FASTA.
The historical `exportFasta_noHeader` suffix returned the same HTML and timing
in the paired test, so it is not a verified plain-file shortcut.

To inspect several scaffolds together, use `section=ScaffoldDetail`,
`page=selectedScaffolds`, and one `scaffold_oids` value containing comma-separated
`TAXON assembled SCAFFOLD` entries. The 21-item inspection link was verified
without adding records to the cart.

The pinned 2018 source dispatches through ScaffoldCart -> SequenceExportUtil ->
MetaUtil::getScaffoldFna and a local SQLite/ZIP lookup, rather than another HTTP
sequence API. Its internal paths are not established public download addresses;
it does not prove today's storage architecture. The alternate
MetaScaffoldGraph full-range display returned identical full DNA for a working
control but no speed advantage. Source hashes and exact diagnostic requests
remain in the consolidated evidence and maintained IMG guide.

## Data Portal metadata, file discovery and restoration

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

## Globus staging boundary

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
[Globus procedure](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/docs/globus-jgi.md) for transfer and receiver commands.

The earlier Workspace scaffold-export attempt failed in the provider's
`scaffold-fasta-export.pl` with a missing BioPerl `Bio::SeqIO` dependency. It was
not fixed by changing local Python packages or renewing a token. Old cart upload
and individual-page benchmark procedures are retained in Git/source evidence,
not presented here as active operating instructions.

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

A successful authenticated request establishes access at the time of that
request. It does not guarantee a fixed session lifetime or predict expiry.
Retain observed renewal/test times in the credential diagnostics, not as a
reusable timeout assumption.

## Recognizing expiry versus a temporary network failure

Network failures and HTTP 429/5xx use the configured delayed retries. An expired
login cannot be repaired merely by waiting. A 401/403 response or a recognized
sign-in page causes an authentication stop. An HTTP 200 alone is insufficient:
the page must identify the exact requested native protein and expose its verified
scaffold relationship. An unexpected response is not accepted as a mapping.
The checkpoint, durable mappings and downloaded cache files are preserved.

## Renewing the browser session used by workers

Sign in through the official [IMG/MER interface](https://img.jgi.doe.gov/cgi-bin/mer/main.cgi).
The maintained `providers/img/img_scaffold_web.py` client accepts a private
Netscape-format cookie jar through the configured `cookie_file` path. Its mode
must be 0600. A copied cURL request is not a cookie jar and must not be executed
as a shell command; the retired experimental cURL importer is not part of the
maintained interface. Supply the renewed cookie jar outside Git and reports.

Verify an authenticated read-only mapping request, including its exact native
protein ID and scaffold link. Replacing the file does not refresh cookies in
existing worker sessions. Resume the same input/checkpoint with new sessions;
previously verified mappings and cached full scaffolds remain reusable.

Current workers use direct selected-scaffold export. Session renewal does not
require rebuilding or reconciling an IMG cart.
