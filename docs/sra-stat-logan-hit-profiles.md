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
location was started with four transfers. This is a snapshot of a changing
public dataset; retain source object names, observed dates and acquisition
provenance. A successful partial copy is not the complete snapshot. A read-only
query of the first downloaded object found STAT rows for hit runs including
`SRR10708494`, `SRR14039562` and `SRR6001689`; it is not a count of coverage
across the complete source.

The first source object inspected has nine Parquet row groups, with roughly
10 million rows in each of its first six groups. Those six groups did not
expose accession min/max statistics. Selective run lookups may therefore need
to scan large parts of the source; this is an observation of one object, not a
claim about every object. A separate accession-oriented index could make
repeated lookups faster. An accession sort was started and stopped, then the
user requested a restart using separate paths. The stopped output is incomplete
and must not be used. No pilot was run. The requested full comparison is to
scan the completed accession-sorted STAT source once, group rows by run, compare
each run with every selected query profile in parallel, and sort each query's
results by distance. The target set is restricted to runs in the LOGAN v1.2
catalogue; runs without usable profiles need explicit unresolved status. Retain
the downloaded source.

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

## One-pass comparison against LOGAN v1.2

[`score_sra_stat_queries.py`](../scripts/deepclust/audit/score_sra_stat_queries.py)
is prepared to stream the completed accession-sorted STAT Parquet **once**,
assemble each LOGAN v1.2 target run's self-count profile, and score it against
all 256 usable hit-run query profiles in parallel. It collapses repeated records
only when the six extracted fields match and reports conflicting or unusable
target profiles separately. It writes a distance for every usable query–target
pair, with no distance cutoff, and then sorts each query's output by distance.
Unsorted intermediate outputs are retained; sorting them is separate from the
single scan of the STAT source. The five hit runs lacking STAT profiles are
listed as unresolved queries.

All inputs, output and scratch directories, worker counts, batches, compression,
and sorting resources are explicit command-line arguments. The sorted STAT
file must be complete before the script runs. With 256 queries and tens of
millions of target runs, output can reach billions of rows; plan storage, file
counts, scratch and runtime before execution. The implementation has not yet
been run end to end on the full source. Its distance calculation was compared
with a previously calculated real hit-run pair; that is not a full workflow
evaluation or a measurement of its performance at scale.

## Later candidate ranking

After the first cohort's groups and data coverage have been reviewed, compare
eligible v1.2 candidate runs to those groups. Establish the v1.0 and v1.2
assembly membership separately from STAT: the taxonomic table itself does not
prove that a LOGAN contig exists in either release. Keep missing STAT profiles,
unknown release membership and sample metadata gaps explicit. Evaluate ranking
against held-out hit runs grouped by BioSample or BioProject and report recovery
at the agreed candidate budget, along with limitations from incompletely known
positives. See the [broader two-method plan](logan-v12-candidate-selection.md).
