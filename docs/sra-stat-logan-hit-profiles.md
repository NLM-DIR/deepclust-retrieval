# SRA STAT profiles for LOGAN hit runs

## Purpose

Compare the taxonomic profiles of SRA runs containing hits to the S. fiordicum
EVE queries. The first cohort is the 261 distinct run accessions in the
[LOGAN hit metadata](../alignments/S_fiordicum_EVE_full_pairwise/logan/logan_protein_sra_metadata.tsv).
These runs correspond to 269 protein rows in the metadata table; preserve the many-to-one
protein-to-run links and do not interpret all cluster-expanded proteins as
independently confirmed hits. The historical search used a permissive E-value;
see the [hit-set description](../alignments/S_fiordicum_EVE_full_pairwise/logan/README.md).

The goal is to understand how hit runs group by their SRA STAT profiles and,
later, to rank other LOGAN v1.2 runs with similar profiles. A similar profile
does not establish that a run contains the query protein; a subsequent sequence
search is necessary.

## How the first 261 runs were selected

The 261 runs were derived from a prior **protein search**, not selected by
STAT similarity or randomly sampled from SRA. The historical sequence of
selection was:

1. Search the two protein queries **S_EVE and I_EVE** against LOGAN50
   nonhuman protein-cluster representatives using DIAMOND `blastp` in
   ultra-sensitive mode. The representative search used E-value **10**, a
   deliberately permissive threshold. It returned 168 alignment rows
   (112 for S_EVE and 56 for I_EVE), identifying **139 distinct clusters**.
2. Retrieve the indexed membership and protein sequences of those 139 clusters:
   **3,545 proteins**. Search these member sequences against both queries. That
   re-search yielded **905 alignment rows for 803 protein IDs**. A cluster
   being selected does not mean that every member independently matched a query.
3. Collapse identical full protein sequences for the representative alignment.
   The 803 matching IDs represented **373 distinct sequences**; four were
   already present in earlier combined or MGnify data, leaving **369 new
   distinct candidates**. The representative for an identical-sequence group
   was its lexicographically first accession. The
   [sequence-group table](../alignments/S_fiordicum_EVE_full_pairwise/logan/logan_hit_sequence_groups.tsv)
   preserves the associated hit IDs.
4. Align the 369 candidates to the S_EVE master and retain those with the
   `xD[DN]x` motif at S_EVE-projected positions 116–119. **269 protein
   representatives** passed this filter; 100 did not. The motif is a
   query-specific selection rule, not an independent proof of homology.
5. Extract the SRA run accession from each retained representative's LOGAN
   protein ID and join those IDs to run and sample metadata. The resulting
   [269-row protein-to-run metadata table](../alignments/S_fiordicum_EVE_full_pairwise/logan/logan_protein_sra_metadata.tsv)
   contains **261 distinct run accessions**: some runs contributed more than
   one retained representative. This exact table is the seed list for the
   STAT analysis. Of those 261 runs, 256 had usable profiles after the approved
   duplicate handling; five had no STAT rows in the downloaded snapshot.

This selection deliberately works through **representative protein IDs after
sequence deduplication and motif filtering**. Consequently, the 261 runs are
not necessarily all SRA runs represented by the 803 matching protein IDs or
all members of the 139 selected clusters. In particular, runs represented only
by a non-representative ID in an identical-sequence group are not automatically
included in the 261-run table. The permissive E-value and motif filtering can
introduce both uncertain positives and selection bias; describe these as
candidate-associated seed runs, not a complete set of confirmed EVE-positive
runs. The source sequence-search and selection counts are recorded in the
[LOGAN search description](../alignments/S_fiordicum_EVE_full_pairwise/logan/README.md).

## Source and access

NCBI's public SRA STAT `tax_analysis` Parquet objects are available without a
BigQuery account at:

```text
s3://sra-pub-metadata-us-east-1/sra_tax_analysis_tool/tax_analysis/
```

The user-provided listing reported **236 objects, 211.2 GiB**. On 2026-12-08,
one object's Parquet schema was inspected using public HTTP range reads and
contained `acc`, `tax_id`, `rank`, `name`, `total_count`, `self_count`,
`ilevel`, `ileft` and `iright`. A copy to the user-approved shared VAST
location completed with four transfers. This is a snapshot of a changing
public dataset; retain source object names, observed dates and acquisition
provenance. A read-only
query of the first downloaded object found STAT rows for hit runs including
`SRR10708494`, `SRR14039562` and `SRR6001689`; it is not a count of coverage
across the complete source.

The first source object inspected has nine Parquet row groups, with roughly
10 million rows in each of its first six groups. Those six groups did not
expose accession min/max statistics. Selective run lookups may therefore need
to scan large parts of the source; this is an observation of one object, not a
claim about every object. The completed workflow sorted STAT by accession to
assemble each run's top taxa, then sorted the reduced profiles by taxon ID for
a one-pass comparison against the selected queries. The target set is restricted
to runs in the LOGAN v1.2 unitig catalogue; runs without usable profiles are
reported separately. The downloaded source was retained.

NCBI documents the [tax_analysis schema](https://www.ncbi.nlm.nih.gov/sra/docs/sra-cloud-based-taxonomy-analysis-table/)
and [STAT analysis information](https://www.ncbi.nlm.nih.gov/sra/docs/sra-cloud-based-taxonomy-analysis-information-table/).
The latter provides analyzed and identified spots, unaligned-only flags and
analysis version information. It is a **separate table** and is not included
in the `tax_analysis/` copy; obtain it separately if needed and authorized.

## First analysis

1. Extract exact `run_accession` values from the supplied hit table, retaining
   the original protein-to-run rows and their provenance. Read the complete
   local `tax_analysis` snapshot and collect rows matching those exact runs.
   Report hit runs with no STAT records separately; a missing profile does not
   mean the query or the taxa are absent.
2. A proposed representation uses `self_count` by tax ID, normalized within
   each run, and keeps the original rank and name alongside the counts. NCBI
   describes `total_count` as including descendants, so summing parent and
   child `total_count` values double-counts. Assignments at different ranks,
   unclassified signal, mixed sequencing methods and changes in the STAT
   reference database can still affect comparisons. Record those limits and do
   not call the resulting fractions measured organism abundances.
3. The first clustering uses Jensen–Shannon distance between normalized
   profiles and average-linkage hierarchical clustering, as confirmed by the
   user. Preserve the underlying
   run-by-taxon values and pairwise distances, not only a dendrogram or labels;
   report runs with zero or unusable profiles separately. Do not impose an
   unapproved clustering cutoff.
4. Review whether groups correspond to biological settings, samples or studies
   using the retained metadata. Closely related runs from the same BioSample or
   project are not independent evidence. The sample taxonomy is not necessarily
   the taxonomy of the organism encoding a hit.

The implementation is
[`cluster_sra_stat_profiles.py`](../scripts/deepclust/audit/cluster_sra_stat_profiles.py).
It requires either an explicit `--stat-glob` or a previously extracted
`--stat-tsv`, plus `--hit-table`, `--run-column`, a fresh
`--output-dir`, an existing VAST `--temp-dir`, `--threads`, `--memory-limit`,
`--distance`, `--linkage` and `--duplicate-policy`. Use the complete downloaded source only after the
copy process has finished; a glob over an active copy could include incomplete
objects. The program joins exact run accessions using DuckDB and writes only the
selected runs' raw STAT rows, normalized self-count profiles, unresolved run
reasons, pairwise distances, linkage, leaf order and a settings summary. It does
not build a second copy of the full STAT database. Duplicate run/tax ID rows,
missing tax IDs and invalid self-counts cause that run to be reported as
unresolved. With `collapse-identical`, repeated records matching across all
six extracted fields count once; conflicting repeated records remain unresolved.
With `unresolved`, any repeated run/tax-ID is unresolved. Zero-total or missing
profiles are also unresolved. The output leaf order is not a cut into a selected
number of clusters. Linkage leaf node numbers refer to the zero-based order of
included runs sorted by accession in `runs.tsv`. Do not run an integrity check
unless explicitly requested.

The program supports Jensen–Shannon distance and single, complete or average
linkage, with the choices supplied on the command line. The user confirmed
average linkage for the first hit-run analysis.

The first full-source run completed with STAT rows for **256 of 261** hit runs.
It clustered 36 runs and reported the other 225 as unresolved: five had no
STAT rows, and 220 had repeated run/tax-ID records. In the six extracted
fields (`acc`, `tax_id`, `rank`, `name`, `self_count`, `total_count`), all
3,139 repeated rows were identical to their first occurrence; tree-coordinate
fields were not compared. The initial clustering therefore covers only 36 runs
and must not be interpreted as clustering the whole hit set. A subsequent
analysis could count identical extracted records once and retain conflicting
records as unresolved, subject to user confirmation. The user approved that
rerun: it included **256 runs**, counted the 3,139 repeated six-field records
once, and left five runs with no STAT rows unresolved: `ERR10677842`,
`ERR10802375`, `ERR11458821`, `ERR11867194` and `ERR11892486`. Original raw
rows and the first output were retained.

### Runs without STAT rows

On 2026-12-09 UTC, NCBI's run-record endpoint returned `is_public=true` and
`static_data_available=1` for all five runs. NCBI's live
`run_taxonomy?acc=...&cluster_name=public` endpoint returned HTTP 200 with an
empty response for each of them; the same endpoint returned a STAT profile for
control run `SRR10708494`. The endpoints checked did not explain the absence.
The runs are:

| Run | Organism | Platform in saved SRA/ENA metadata |
|---|---|---|
| [ERR10677842](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR10677842) | *Diaphora mendica* | PacBio Sequel IIe |
| [ERR10802375](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR10802375) | *Idaea dimidiata* | PacBio Sequel IIe |
| [ERR11458821](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR11458821) | *Agrotis clavis* | PacBio Sequel IIe |
| [ERR11867194](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR11867194) | *Subcoccinella vigintiquattuorpunctata* | PacBio Sequel IIe |
| [ERR11892486](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR11892486) | *Pyrrhosoma nymphula* | PacBio Revio |

All five are PacBio WGS runs. Of the 261 hit runs, 11 are labeled PacBio in the
saved SRA/ENA metadata; the other six **do** have STAT profiles and were included
in the clustering:

| Run | Instrument | Organism |
|---|---|---|
| ERR11641051 | Sequel IIe | *Subacronicta megacephala* |
| ERR11641071 | Sequel IIe | *Tetragnatha montana* |
| ERR12055565 | Revio | *Odontomyia ornata* |
| ERR12120040 | Revio | *Pollenia griseotomentosa* |
| ERR7123976 | Sequel IIe | *Pollenia angustigena* |
| SRR19158456 | Sequel II | *Branchinecta lindahli* |

The shared PacBio platform is not an established explanation for missing STAT
profiles; PacBio runs can have STAT output. Missing taxonomy output
does not establish that the runs are withdrawn or lack sequence data. NCBI's
[STAT method](https://www.ncbi.nlm.nih.gov/sra/docs/sra-taxonomy-analysis-tool/)
describes the taxonomic analysis; the run records and endpoint responses should
be rechecked before reporting current status.

On 2026-12-09 UTC, NCBI's live `run_taxonomy` endpoint returned STAT version
2.1.0 for all six PacBio runs with local profiles. The returned values below
are the endpoint's reported spot counts, not abundance estimates:

| Run | Taxon rows | Spots analyzed | Spots identified |
|---|---:|---:|---:|
| [ERR11641051](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?acc=ERR11641051&cluster_name=public) | 456 | 2,317,732 | 2,036,017 |
| [ERR11641071](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?acc=ERR11641071&cluster_name=public) | 520 | 2,027,952 | 421,496 |
| [ERR12055565](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?acc=ERR12055565&cluster_name=public) | 674 | 7,939,006 | 4,292,511 |
| [ERR12120040](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?acc=ERR12120040&cluster_name=public) | 717 | 3,647,456 | 2,475,489 |
| [ERR7123976](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?acc=ERR7123976&cluster_name=public) | 528 | 2,312,327 | 1,292,394 |
| [SRR19158456](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?acc=SRR19158456&cluster_name=public) | 589 | 1,269,168 | 886,180 |

The closest pair in this first tree was `SRR10083440` and `SRR10083445`
(Jensen–Shannon distance 0.0087), both annotated as Ebola virus runs from
BioProject `PRJNA564445`. `SRR12381740` and `SRR12381746`, annotated as
*Cryptotermes secundus* and belonging to different BioProjects, had distance
0.0107. These comparisons describe whole-run profiles and do not identify the
organism encoding a LOGAN protein. These examples are selected from the closest
pairs; they are not evidence of generalized retrieval performance.

## Top-100 taxon search: method and attribution

The user proposed reducing each run to its 100 most abundant taxa, sorting the
reduced records by taxon ID, looking up all runs for a taxon together, and
scoring all query profiles during one pass. The user also specified zero padding
for profiles with fewer than 100 taxa and the smaller taxon ID as the tie
breaker. This workflow combines those ideas with the established Jensen–Shannon
distance; Jensen–Shannon distance itself is not a new invention.

The procedure used for this snapshot is:

1. Start with the deduplicated, usable STAT profiles of the 256 S. fiordicum
   EVE hit runs. These **query profiles are whole SRA runs**, not the S_EVE and
   I_EVE protein sequences. The five hit runs without STAT rows do not have a
   query profile. The S_EVE and I_EVE protein sequences are used later in
   TBLASTN.
2. Read the copied STAT records and group them by exact run accession. For
   each run, collapse identical records in the six fields `acc`, `tax_id`,
   `rank`, `name`, `self_count` and `total_count`. Do not add identical copies
   together. If records for the same run and taxon conflict in those fields,
   or a required taxon ID or count is invalid, mark the profile unresolved.
   The deduplication does not compare STAT tree-coordinate fields.
3. Use positive `self_count` values, not `total_count`, to rank taxa within a
   run. `total_count` includes descendants and would double-count if summed
   across the hierarchy. Sort by descending `self_count`; break equal counts by
   ascending numeric taxon ID. Retain at most 100 taxa. A profile with fewer
   than 100 has zero-filled positions with no taxon ID; those positions do not
   contribute to the distance. Zero-total profiles are unresolved.
4. For each retained taxon, divide its `self_count` by the sum of the retained
   top-100 counts. Thus the retained fractions sum to 1. Counts outside the
   top 100 are discarded before renormalization. Apply the same procedure to
   each query and each target; the result is an approximation to comparison of
   their full STAT profiles.
5. Sort the reduced target records by taxon ID. Build a lookup from each query
   taxon to the query profiles containing it. Scan the reduced target records
   once: for each shared taxon, update the appropriate query–target distance
   accumulators in parallel. Taxa that occur in no query need no distance
   update. The user requested this taxon-first organization to avoid repeatedly
   scanning the full database.
6. Complete the distance for each usable target and each query, then write a
   separate ascending-distance result for each query. The candidate target
   universe is the LOGAN v1.2 **unitig metadata catalogue**, intersected with
   usable STAT profiles; this choice does not by itself establish that the run
   has contigs. Unresolved targets and query runs are listed separately.

### Distance calculation

Let `p_i` and `q_i` be the normalized top-100 `self_count` fractions for a
target run and a query run, respectively, at taxon `i`; an absent taxon has
fraction zero. Let `m_i = (p_i + q_i) / 2`. With base-2 logarithms:

```text
JSD(p, q) = 1/2 * Σ p_i log2(p_i / m_i)
          + 1/2 * Σ q_i log2(q_i / m_i)

distance(p, q) = sqrt(JSD(p, q))
```

Terms with zero numerator contribute zero. This is **distance**, not the
unsquared Jensen–Shannon divergence: it ranges from 0 for identical normalized
profiles to 1 for profiles with no shared taxon IDs. For example, profiles
`p = (0.6, 0.3, 0.1)` and `q = (0.5, 0.5, 0)` have divergence approximately
0.07151 and distance approximately **0.26741**.

The implemented sparse update is mathematically equivalent for normalized
profiles. Start with divergence 1 and, for each shared taxon with `p_i > 0` and
`q_i > 0`, subtract:

```text
1/2 * [p_i log2(1 + q_i/p_i) + q_i log2(1 + p_i/q_i)]
```

After summing the shared-taxon corrections, clip floating-point rounding to
the interval [0, 1] and take the square root. Taxa not shared by a query and a
target require no update. This is exact for the **top-100 renormalized**
profiles, not necessarily for the original full profiles.

### Why reduce the full profiles?

Comparing every taxon in every full STAT profile was a poor fit for the
intended first-pass search across tens of millions of runs. The original sorted
STAT snapshot contained **18.7 billion rows**, including long tails of
low-count taxa. Comparing every full target with all 256 queries requires
processing many entries and maintaining billions of query–target results.
Before it was stopped, the original full-profile comparison had taken over an
hour including catalogue loading and had scored only a small fraction of the
target population. No completed full-profile runtime or direct full-scale
speedup measurement is available.

Low-count assignments can also reflect sampling depth, classification and
reference-database differences, and sample-specific noise. Giving every rare
taxon a role in an initial whole-run similarity calculation can make the ranking
sensitive to details that do not describe the dominant sample composition.
This is a reason to test a reduced representation, not proof that every rare
assignment is noise or that full-profile Jensen–Shannon distance is invalid.

The user's top-100 approach bounds each run to at most 100 nonzero taxa and
allows taxon-oriented lookup and a single comparison pass. In this particular
snapshot, the accession-sorted full STAT Parquet was approximately **225 GiB**;
the taxon-sorted top-100 Parquet was approximately **32 GiB**, including
zero-padded positions. These files have different columns and layouts, so the
size difference is not a controlled compression benchmark. The reduction also
does not by itself guarantee any particular search speedup.

The tradeoff is that top-100 renormalization discards all remaining taxa and
can inflate the relative contribution of the retained taxa. In an exploratory
comparison of the 256 query profiles before the final numeric taxon-ID tie
rule, the top 100 retained a median **99.96%** of their positive self-count
mass, but the least-concentrated profile retained only **78.5%**. This result
does not establish retention across all LOGAN targets or quantify the effect
of the later tie rule. Rare but biologically meaningful taxa can be lost, so
the top-100 distance is a candidate-ranking approximation, not a replacement
for full-profile analysis in every research question.

The scorer is
[`score_top100_taxid.py`](../scripts/deepclust/audit/score_top100_taxid.py).
It accepts explicit input paths and operational settings, accumulates one
correction per query–target pair in memory, reads the taxon-sorted Parquet
once, and emits the distance-sorted query files and unresolved lists. The
top-100 extraction and taxon sort in this run were one-time procedures; their
original temporary build scripts were not retained. The older
[`score_sra_stat_queries.py`](../scripts/deepclust/audit/score_sra_stat_queries.py)
describes the earlier full-profile accession-sorted approach and was not the
scorer used for the finished top-100 results.

The completed comparison read 4,212,906,300 padded target-profile rows and
compared **256 queries** with **36,269,891 usable** runs from a catalogue of
38,072,291 distinct runs. The catalogue also contained 1,802,400 runs without
a usable profile. The scorer reported a finished run and wrote one sorted file
per query. [The global histogram](../figures/sra_stat_global_nearest_query_distances.png)
uses each usable target's minimum distance to any of the 256 queries; it is a
distribution of runs, not all query–target pairs. It includes the query runs
themselves where present. The 1,802,400 unresolved runs have no distance in
that histogram.

### Candidate selection and sequence search

For the follow-up contig search, merge the per-query rankings by distance,
exclude a query's match to itself, and retain each target only at its closest
eligible query. Restrict that list to runs with a positive v1.2 **contig**
count and no positive v1.0 contig count in the published statistics. A missing
v1.0 count or missing v1.0 record is **unknown**, not proof of absence from
v1.0. A contig-statistics record also does not prove current object availability.

The first follow-up searched ten runs, then proceeded through the ranking until
ten consecutive runs had no TBLASTN hit. It stopped at distance **0.0173541**.
This was an operational stopping rule, not a demonstrated biological cutoff:
the subsequent continuation found a hit beyond it. The user then requested
continuation through distance **0.05**. The
[`search_ranked_to_distance.py`](../scripts/deepclust/providers/logan/search_ranked_to_distance.py)
implementation merges the sorted query streams and searches eligible runs up to
the supplied limit; the two staged searches do not imply that more distant runs
cannot contain a hit.

The search streams each run's current public LOGAN contigs to TBLASTN with the
S_EVE and I_EVE protein queries, E-value 0.01, SEG enabled and a limit of
10,000 target sequences. These settings are recorded in the run configuration;
they are not universal significance criteria, and reported E-values depend on
the searched subject. Full LOGAN assemblies are not retained. When a contig
has an HSP, it is retrieved and Prodigal is run in metagenomic mode. A predicted
protein is retained when its predicted ORF overlaps a TBLASTN HSP on the same
strand; overlap is candidate evidence and does not by itself establish the
function or complete structure of the protein. Preserve hit coordinates,
alignment statistics, full hit contigs, predicted sequences and run provenance.

The run-to-protein helpers are
[`run_to_proteins.py`](../scripts/deepclust/providers/logan/run_to_proteins.py)
and [`continue_ranked_runs.py`](../scripts/deepclust/providers/logan/continue_ranked_runs.py).
The public `c/` object paths are current objects, not immutable version-pinned
snapshots; record the retrieval time and source when interpreting results.

### Interpretation and limits

- A low distance means similar **top-100 STAT assignments for the whole run**.
  It does not prove a query protein, a common host, or sequence homology.
- The normalization discards the relative mass below the top 100, which can be
  substantial for diverse samples. Different ranks, unclassified reads,
  sequencing methods and STAT reference versions affect profiles.
- Duplicate and conflicting-record policies and the released STAT snapshot
  change the population eligible for comparison. Missing rows can include runs
  whose online STAT summary exists but contains no taxon entries.
- A full-profile versus top-100 exploratory comparison of the 256 query runs
  found the same connected groups at cutoff 0.10 before the numeric taxon-ID
  tie rule was added. This is not a validation across all LOGAN targets or of
  the final tie-adjusted profiles; the cutoff is exploratory.
- The contig candidate list depends on incomplete release statistics. The
  v1.0 missing/absent statuses cannot be interpreted as confirmed v1.2-only.
- Description embeddings and their FAISS search are a separate semantic
  method; they do not compute this taxonomic distance.

## Later candidate ranking

After the first cohort's groups and data coverage have been reviewed, compare
eligible v1.2 candidate runs to those groups. Establish the v1.0 and v1.2
assembly membership separately from STAT: the taxonomic table itself does not
prove that a LOGAN contig exists in either release. Keep missing STAT profiles,
unknown release membership and sample metadata gaps explicit. Evaluate ranking
against held-out hit runs grouped by BioSample or BioProject and report recovery
at the agreed candidate budget, along with limitations from incompletely known
positives. See the [broader two-method plan](logan-v12-candidate-selection.md).
