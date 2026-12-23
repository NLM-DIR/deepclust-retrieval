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

## Group-specific STAT indexes

Use one of these files to compare the composition of a single group across
runs. For example, the archaeal index ranks only archaeal taxa. An archaeal
taxon can enter the top ten even when it is below rank 100 across the entire
run. Filtering the historical top-100 file would lose that information.
The original whole-taxonomy index remains available for whole-run comparisons.

| Group | NCBI root | Maximum taxa per run | Taxon-sorted Parquet |
| --- | ---: | ---: | --- |
| Bacteria | 2 | 75 | `stat_bacteria_top75_taxid_sorted.parquet` |
| Archaea | 2157 | 10 | `stat_archaea_top10_taxid_sorted.parquet` |
| Viruses | 10239 | 20 | `stat_viruses_top20_taxid_sorted.parquet` |
| Eukaryota | 2759 | 30 | `stat_eukaryota_top30_taxid_sorted.parquet` |

**Interpret fractions within a group.** If a taxon has 12 of 20 retained
archaeal counts, its fraction is 0.6 even if the run has millions of
bacterial counts. The fraction cannot tell you what share of the sample is
archaeal. A single positive taxon gives a fraction of 1 even with little
evidence. Inspect `self_count` alongside fractions for low-count profiles.
Use the full source when absolute group abundance or the discarded tail matters.

### Choice of limits

The pilot used 128 evenly spaced row groups from the accession-sorted source
(zero-based indices from `numpy.linspace(0, 152274, 128, dtype=int)`). Both
edge accessions of each row group were excluded to avoid incomplete runs.
This left 35,882 runs. Each nonempty group in each usable run contributed
one observation. For each candidate limit, retention is the sum of the selected
positive counts divided by the sum of **all** positive counts in that group,
before normalization.

The tested limits were 5, 10, 20, 30, 50, 75 and 100. The smallest tested
limit retaining ≥95% of the counts in ≥95% of nonempty pilot profiles was
chosen separately for each group.

| Pilot group | Nonempty runs | Median positive taxa | Selected limit | Mean retention | Runs retaining ≥95% | At next smaller limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bacteria | 29,894 | 55 | 75 | 99.32% | 96.03% | 93.58% at 50 |
| Archaea | 8,650 | 2 | 10 | 99.32% | 95.92% | 91.51% at 5 |
| Viruses | 21,742 | 8 | 20 | 99.59% | 97.47% | 91.59% at 10 |
| Eukaryota | 22,588 | 32 | 30 | 99.37% | 95.33% | 89.86% at 20 |

The pilot samples file regions. It can underrepresent very large profiles
that cross row-group boundaries. Count retention measures how much mass
survives truncation. It gives no guarantee that the nearest-neighbor order
or a particular rare taxon will survive.

### Full source results

The 2026-12-21 build covered **18,711,457,071 STAT rows** and
**42,129,063 distinct run accessions**. The original global Parquet has
4,212,906,300 rows including padding, or 100 positions per accession.
The group indexes count each accession once as usable, empty or invalid.
Each output row count below includes the single status row for each empty
profile. A run may contribute to several groups.

| Group | Nonempty runs | Empty runs | Output rows | Mean retention | Runs retaining ≥95% |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bacteria | 36,324,256 | 5,804,807 | 1,621,997,103 | 99.221% | 95.335% |
| Archaea | 11,168,050 | 30,961,013 | 70,143,074 | 99.113% | 94.988% |
| Viruses | 26,884,208 | 15,244,855 | 255,546,299 | 99.552% | 97.601% |
| Eukaryota | 28,419,793 | 13,709,270 | 586,069,913 | 99.519% | 96.574% |

The four Zstandard-compressed Parquets contain 2,533,756,389 rows and occupy
27.93 GiB in total. Every column was read back and compared with its
validated postings. The schema matches the whole-taxonomy index.

Both percentages use nonempty group profiles only. Mean retention gives
each run equal weight. In the full data, **10,608,360 of 11,168,050**
nonempty archaeal profiles retained at least 95% of their counts with
ten taxa. This is 0.012 percentage points below the pilot target. The
published limit remains ten so the full calculation evaluates the same
choice made on the pilot.

The builder collapsed 163,256,248 duplicate rows and found zero invalid
runs. Among distinct positive run–taxon records, 32,244,422 mapped outside
the four roots and 847,004 lacked a resolved ID in the taxonomy snapshot.
A taxon present in multiple runs contributes once per run.

### Construction and interpretation

1. Read `stat_sorted.parquet` in accession order across all SRA runs.
   Worker boundaries fall strictly between accessions. A run can span
   multiple Arrow batches and reader windows.
2. Collapse repeated identical records using the six STAT fields described
   in the whole-run procedure. Conflicts for one taxon invalidate the run
   across all groups. A missing or nonpositive taxon ID, or a missing or
   negative self count, also invalidates it. Null ranks are permitted.
3. Trace ancestry in the 2026-11-08 NCBI taxonomy snapshot using
   `nodes.dmp` and `merged.dmp` (taxdump SHA-256
   `3a71c070e0cf65e9a3b74d34e4dde6b1ae69f2a5923cd1e2a04843f56e0745f2`).
   Include each root and all its descendants. Resolve merged IDs only
   for lineage membership and retain the original STAT IDs for ranking
   and scoring. Assignments above the four roots, such as cellular
   organisms (131567), contribute to none of the four profiles. Unknown
   IDs are counted separately. No count is distributed among descendants.
4. For each group, rank positive `self_count` values in descending order.
   Ties favor the smaller original numeric taxon ID. Divide each retained
   count by the retained sum for that run and group. One run may have
   a nonempty profile in more than one group.
5. Write the same six columns as the global index, sorted by numeric
   `tax_id`, then `acc`, with null taxa last. Positions are ranks
   within the run and group, starting at 1. The sparse representation
   omits unused zero positions.

| Status | Rows for this run and group | Treatment |
| --- | --- | --- |
| `ok` | One row per retained taxon, fractions sum to one | Eligible for comparison |
| `zero_self_count` | One position-1 row with null taxon, zero count and zero fraction | Group has no usable positive assignments |
| `conflicting_or_invalid` | One position-1 row with null taxon, zero count and zero fraction | Exclude the entire run |

An accession without any source rows has no record. Count profiles using
`position = 1`, and require `status = 'ok'` for usable profiles.
The physical columns are `acc` (string), `position` (int16), `tax_id`
(int32), `self_count` (int64), `fraction` (float64) and `status` (string).

### Querying one group

Use the same group index for both query and target. The following DuckDB
example takes an explicit index path and a list of exact SRA run accessions
and returns only usable rows in the query format of
[the taxon-sorted scorer](../scripts/deepclust/audit/score_top100_taxid.py).

```python
def query_profiles(connection, index_path, accessions):
    return connection.execute("""
        SELECT acc, tax_id, fraction
        FROM read_parquet(?)
        WHERE status = 'ok' AND acc IN (SELECT unnest(?))
        ORDER BY acc, position
    """, [str(index_path), list(accessions)]).fetchall()
```

Check missing queries separately by selecting `acc, status` at position 1
without a status filter. Write the usable rows with the header
`acc<TAB>tax_id<TAB>fraction` for `--queries`. Supply the same Parquet
as `--stat`. The scorer's catalogue still limits its target universe.
The index itself contains every source accession. Group-specific distances
are conditional on group membership and should be interpreted separately
from whole-run distances.

### Asgard hit distribution across SRA runs

Of 56,946 runs with at least one direct Asgard STAT assignment, 39,619
(69.57%) had one to nine hits. The median was three. Five runs reached
one million hits. This full-snapshot count includes all library types.
Each hit is a k-mer assignment. It cannot be interpreted as an individual
sequencing read.

[![Log–log histogram of direct Asgard STAT hits in 56,946 SRA runs](../figures/asgard-stat-counts.png)](../figures/asgard-stat-counts.png)

Both axes are logarithmic. Bins include their lower bound and exclude
their upper bound. The [supporting data](../data/project-evidence.json)
are under `Asgard_STAT_hit_histogram`.

### Asgard run distances with and without other groups

**45 of 190 pairs got closer** when the 20 highest-ranked Asgard runs
were compared using the Archaea top 10 instead of the global top 100.
The other 145 moved farther apart. None fell below 0.05. These are
distances between run-level taxonomic profiles. They do not measure
nucleotide divergence between genomes.

We defined the 20 runs by the [earlier direct Asgard count ranking](five-protein-homology-search.md#screening-additional-runs-by-direct-asgard-counts)
in the full STAT snapshot, independent of both truncated indexes.
The ranking sums positive direct counts for NCBI taxon 1935183 and its
descendants. All comparisons used the same square root of base-2
Jensen–Shannon divergence, with each profile normalized over its own
retained positive counts. Smaller distances indicate greater similarity.
The control includes every positive archaeal taxon from the full source.
It separates the effect of restricting the profile to Archaea from the
additional effect of the ten-taxon cutoff. All three profiles were nonempty
for each of 56,969 distinct runs checked. Recomputing the archaeal top ten
from full profiles reproduced the indexed IDs and counts for every run.

| Pair among the 20 runs | Global top 100 | Archaea top 10 | All Archaea |
| --- | ---: | ---: | ---: |
| SRR31926139 / DRR915101 | 0.724229 | 0.179336 | 0.191405 |
| DRR915101 / SRR31926144 | 0.809342 | 0.398146 | 0.416045 |
| DRR915101 / SRR31926142 | 0.861108 | 0.473195 | 0.477921 |
| SRR40548827 / SRR40548826 | 0.085369 | 0.086205 | 0.145070 |
| SRR32478352 / SRR32478353 | 0.093287 | 0.138969 | 0.089447 |
| **Median of all 190 pairs** | **0.636508** | **0.761171** | **0.750864** |

The first pair had the largest decrease. Both runs assigned all their
direct Asgard counts to *Promethearchaeum syntrophicum* (taxon 2594042).
The counts were 4,205,155 in SRR31926139 and 3,863,837 in DRR915101.
This taxon accounted for 17.18% and 76.94% of their global top-100 counts.
Within the archaeal top ten, the shares rose to 93.59% and 99.97%.
Using all archaeal taxa gave 92.74% and 99.97%. The common taxon has
similar weight once the other groups are removed.

Of the 45 decreases, 39 persisted with all archaeal taxa. In total, 44
pairs were closer in the untruncated archaeal comparison than in the
global comparison. The minimum also changed. SRR40548827 / SRR40548826
was closest with both truncated indexes, whereas SRR32478352 / SRR32478353
was closest using all archaeal taxa. Each minimum was unique.

#### Three earlier queries against 56,946 Asgard-positive runs

The [three earlier query runs](five-protein-homology-search.md#5-use-sra-stat-to-select-other-runs-then-search-their-dna)
had no direct Asgard counts. Each was scored against the same 56,946
Asgard-positive targets. The table gives the closest target **within that
set** for each representation. The final column counts same-target distance
decreases from global top 100 to Archaea top 10.

| Query | Global top 100 | Archaea top 10 | All Archaea | Closer |
| --- | --- | --- | --- | ---: |
| DRR438494 | SRR30852966 (0.811296) | SRR22252635 (0.323333) | SRR22252641 (0.401630) | 178 |
| SRR26425196 | ERR17627273 (0.455237) | SRR25366994 (0.631255) | SRR9852176 (0.639512) | 429 |
| DRR438509 | SRR30852966 (0.790932) | SRR22252635 (0.314681) | SRR22252641 (0.390270) | 179 |

Across 170,838 comparisons, 786 moved closer (600 distinct targets),
170,048 moved farther apart and four stayed equal within 1e-12.
Of the 786 decreases, 754 persisted with all archaeal taxa. None of
the three methods produced a distance below 0.05. All nearest targets
were unique, although 99,278 top-ten distances tied at 1 because no
retained taxon was shared.

A close archaeal match may come from other archaeal lineages. For example,
DRR438509 / SRR22252635 changed from 0.924065 to 0.314681 and gave
0.407227 with all Archaea. SRR22252635 had 81 direct Asgard counts,
none in its ten retained archaeal taxa. SRR9852176 had just one direct
Asgard count. Across the target set, 4,723 runs retained an Asgard taxon
in the global top 100 and 15,448 in the archaeal top 10, with 3,574 in both.
For complete Asgard detection, select targets from the full STAT counts
before ranking by profile similarity.

#### Reranking the saved neighbors

The original global search selected ten neighbors per query across all
usable SRA profiles. All 30 saved distances reproduced within 1e-11.
We rescored those same pairs separately. Neither the queries nor these
20 distinct previous neighbors had direct Asgard counts. The counts
below use the strict distance threshold of less than 0.05.

| Query | Pairs closer with Archaea top 10 | Below 0.05 globally | Below 0.05 with top 10 | Below 0.05 with all Archaea |
| --- | ---: | ---: | ---: | ---: |
| DRR438494 | 10/10 | 0 | 6 | 5 |
| SRR26425196 | 0/10 | 0 | 0 | 0 |
| DRR438509 | 10/10 | 1 | 6 | 6 |

Eleven pairs newly crossed below 0.05. Ten of those stayed below it
with all archaeal taxa. The exception was DRR438494 / DRR438500
(0.108966 globally, 0.044909 with ten archaeal taxa and 0.050553
with all archaeal taxa). DRR438494 / DRR438496 moved from 0.146587 to
0.009889 and remained close at 0.022041 with all Archaea.
SRR26425196 had only 441 positive archaeal counts, of which 320 were
retained. Its distances are sensitive to the small number of observations.

The comparison outputs are `top20.tsv` (190 unordered pairs),
`asgard.tsv` (170,838 query–target pairs), `previous.tsv` (30 saved
pairs), `profiles.tsv` (counts and taxon support) and `summary.json`.
The distance columns are `global_100`, `archaea_10` and `full`, where
`full` means all positive archaeal taxa. Negative changes indicate closer
profiles. These results cover the stated target sets. A new search across
all SRA runs would be required to establish global archaeal nearest neighbors.

### Rebuilding and validation

Use the [Python builder](../scripts/deepclust/audit/build_stat_groups.py),
its adjacent [C++ helper](../scripts/deepclust/audit/stat_groups.cpp) and
[example configuration](../config/stat-groups.example.json). The build
uses Python 3.11, NumPy, PyArrow 26 and a C++17 compiler with static
libstdc++ support on 64-bit Linux. Keep the input Parquet and the taxonomy
files unchanged throughout both stages. Set the source, taxonomy directory,
compiler and a dedicated new output directory in your own configuration.
Create the output directory before running the commands.

```bash
python -B scripts/deepclust/audit/build_stat_groups.py --config "$SETTINGS" --stage extract
python -B scripts/deepclust/audit/build_stat_groups.py --config "$SETTINGS" --stage publish
```

Extraction uses eight workers and a 96 GiB process address-space limit in
the example. Each worker closes its reader every 128 row groups while
carrying forward the unfinished run. The intermediate files contain packed
postings and an ordered accession inventory per worker. The publish stage
validates run coverage, group membership, ranks, tie order, statuses and
fraction sums. A stable counting sort puts postings in taxon and accession
order. The builder reads back every output column and checks it against the
validated postings before renaming each Parquet. It writes per-group JSON
summaries and a final `complete.json` receipt, then removes the intermediate
posting and accession files. Treat a directory without the final receipt
as incomplete. The publish stage creates local files only.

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
