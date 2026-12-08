# Finding additional LOGAN v1.2 runs for a protein query

This is a proposed analysis, not a completed search. Its objective is to rank
LOGAN v1.2 SRA runs that were not represented in v1.0 for a later TBLASTN
search of an explicitly supplied protein FASTA. Two independent methods use
(1) descriptions of runs with query hits and (2) NCBI SRA STAT taxonomic
profiles of those runs. Similarity identifies candidates, not sequence hits.
Neither method is expected to recover every run containing a homolog.

## BigQuery access request

The following text can be adapted for the administrator of an approved Google
Cloud project. Confirm the Google account used for login and the project ID with
the administrator; neither is assumed here.

> **Subject: BigQuery access for LOGAN v1.2 metagenomic candidate selection**
>
> I request access for `[GOOGLE ACCOUNT]` to run read-only BigQuery queries in
> `[APPROVED JOB/BILLING PROJECT]` against public NCBI SRA metadata and STAT
> taxonomy tables. Please grant `roles/bigquery.jobUser`, or an equivalent
> narrowly scoped permission including `bigquery.jobs.create`, on that project.
> Please confirm the project ID, billing arrangement, applicable quota and
> spending limit, and any institutional rules for querying and exporting public
> SRA metadata. The source data is in the `US` BigQuery location.
>
> The purpose is to prioritize LOGAN v1.2 SRA runs for a protein-homology search.
> We will compare the taxonomic profiles of runs with established query hits
> to profiles of candidate runs, and separately compare sample descriptions.
> Candidate runs will then require a sequence search to confirm hits. This
> supports broader coverage of the 2024–2025 runs added to v1.2 without first
> searching every LOGAN assembly. It does not claim complete recovery.
>
> We request a staged pilot: check access and query plans, obtain a dry-run
> estimate, then run an explicitly cost-capped query after the estimate and
> budget are approved. The full analysis and any export or storage would be
> planned separately after the pilot. We will retain query provenance, report
> actual usage, and follow the approved retention and cost controls.

The specific source tables are `nih-sra-datastore.sra.metadata`,
`nih-sra-datastore.sra_tax_analysis_tool.tax_analysis`, and
`nih-sra-datastore.sra_tax_analysis_tool.tax_analysis_info`. Access to query
the referenced public tables must also be available; successful schema access
alone does not prove permission to read data. A writable dataset or export
destination would require separately scoped permissions and a later explicit
decision. [Google's query permissions](https://docs.cloud.google.com/bigquery/docs/running-queries)
and [Job User role](https://docs.cloud.google.com/bigquery/docs/access-control)
describe the requirements.

### Why this can improve the scan

LOGAN v1.2 spans millions of assembled runs, making a full protein-to-contig
search expensive. The approach uses known hit-containing runs as examples, then
identifies later candidate runs with similar sample descriptions or STAT
taxonomic profiles. TBLASTN can then test the selected full contigs. The intended
improvement is more promising runs searched for a given compute and storage
budget, potentially including environments overlooked by a text-only search.
The actual gain is unknown until a held-out comparison and sequence searches are
performed; neither similarity method proves that a run contains the query.

### Pilot and controls

1. Confirm job project, account, permissions, billing, US location and a cost
   ceiling. Verify the query FASTA and hit-run set; use only approved input.
2. Inspect schema and estimate bytes with a dry run. On 2026-12-08 the STAT
   table metadata reported approximately 18.7 billion rows and 1.65 TB logical
   size; this is table size, not a predicted per-query charge. A `LIMIT` or a
   small number of requested accessions does not by itself guarantee a small
   scan. Estimate the actual proposed query, and compare batching approaches.
3. With an agreed byte cap, test the positive-run metadata and STAT retrieval;
   record job ID, bytes processed and billed, results, missing profiles and
   any access or version differences. Then plan a separate candidate-run query
   and compare the two ranking methods using the evaluation below.
4. Select a candidate budget and TBLASTN settings explicitly. Compare hit
   recovery against the agreed baseline, including held-out runs and an
   appropriate background, and report compute, data volume and uncertainty.

For on-demand billing, use `maximum_bytes_billed` to reject queries above the
agreed limit and dry-run first. Capacity-based billing uses a different cost
model. [Google's cost guidance](https://docs.cloud.google.com/bigquery/docs/best-practices-costs)
explains both; no amount or budget is assumed in this plan.

## Shared inputs and release inventory

1. Identify the exact query FASTA, its checksum and the completed search that
   supplies the positive run set. Preserve each original hit row, query ID,
   protein/contig ID, alignment metrics, source release, parameters and run
   accession. Validate the protein-to-run relationship rather than extracting
   an accession from an unverified identifier. Deduplicate only for run-level
   comparisons and retain the links back to all hit rows. Define the hit
   acceptance rule explicitly; representative hits, expanded cluster members
   and revalidated contig matches are distinct evidence. If there are multiple
   queries, retain query-specific seed sets as well as any requested union.
2. Build a release inventory by exact SRR/ERR/DRR accession using the
   [v1.2 unitig metadata CSV](https://github.com/IndexThePlanet/Logan/blob/main/SRA_list.md),
   [v1.2 contig statistics](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md),
   and [v1.0 statistics](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.md).
   Record source URLs, acquisition dates, checksums, schema and duplicate
   accession checks. The publisher describes the CSV as unitig metadata, not
   an authoritative list of available contig objects. Retain the union of
   these sources and separate release and assembly-type indicators; do not
   silently drop a row missing from one input.
3. For each run retain v1.2 unitig membership and v1.0/v1.2 contig status:
   positive count, zero count, missing count, or no row. These are statistics
   records, not live object checks. Define the candidate population explicitly:
   for example, positive v1.2 contig count and no positive v1.0 contig count,
   with v1.0 zero, missing and absent separated. A missing or absent v1.0
   record is **unknown**, not proof of absence. If the question instead means
   absence from v1.0 unitigs, independently obtain and validate the relevant
   v1.0 unitig evidence; do not substitute contig status.
4. Attach available SRA metadata by exact run accession. Retain source fields,
   including sample, study and BioProject IDs, organism, assay/library type,
   sample name and sample attributes. Build a compact, labeled description from
   fields actually available; retain field provenance and mark missing values.
   Do not invent descriptions or use one arbitrary value to resolve conflicting
   records. The [NCBI metadata schema](https://www.ncbi.nlm.nih.gov/sra/docs/sra-cloud-based-metadata-table/)
   documents an array of sample attributes; inspect the downloaded CSV's real
   headers and encoding before assuming those fields are present.

The existing [release comparison](representative-search-comparison.md#logan)
reports 10,866,909 v1.2-only runs in a comparison of **positive contig counts**;
it also reports missing and zero counts. This is a useful scale estimate, not a
complete list of all accessions proven absent from v1.0. LOGAN reports about
37.4 million v1.2 contig-bearing runs; its v1.2 metadata CSV is described as
approximately 11 GB. Verify current source sizes and local cached copies first.
The existing S. fiordicum [LOGAN hit metadata](../alignments/S_fiordicum_EVE_full_pairwise/logan/README.md)
is a possible source only if its query and hit definition are confirmed to be
the requested ones. The location and identity of `q.faa` are not yet established.

## Method 1: similar run descriptions

1. Inspect descriptions and structured attributes of positive runs, including
   missingness, repeated BioSamples and studies, and generic template text.
   Preserve original values; prepare normalized text separately with recorded
   transformations. Keep organism, biome, tissue, environment and library
   attributes separately so that evidence can be explained.
2. Compare each eligible v1.2 candidate to positive-run descriptions. Candidate
   approaches for evaluation include field-aware lexical similarity (such as
   TF-IDF) and semantic embeddings; neither the model nor a score threshold is
   selected here. Index or batch comparisons rather than materializing every
   candidate-by-positive pair. Control the effect of repeated boilerplate and
   study-specific identifiers; retain the best supporting positive run and
   matching fields, plus enough evidence to inspect alternative matches.
3. Output a ranked run table with scores, source descriptions, supporting
   positive-run IDs, release/contig status, missingness and method/version.
   A run with missing descriptions remains unscored rather than a negative.
   Track the number of distinct runs, samples and projects; many runs from one
   sample should not masquerade as independent evidence.

This method can find similar environments even when STAT is unavailable, but
submitter text can be incomplete, generic, inconsistent or unrelated to the
organism encoding the hit. A similar description is not evidence of the gene.

## Method 2: similar NCBI STAT profiles

1. Use BigQuery's [`nih-sra-datastore.sra_tax_analysis_tool.tax_analysis`](https://www.ncbi.nlm.nih.gov/sra/docs/sra-cloud-based-taxonomy-analysis-table/)
   joined by `acc` to the release inventory and positive runs. Capture
   `tax_id`, `rank`, `name`, `self_count`, `total_count` and tree coordinates.
   Also obtain [`tax_analysis_info`](https://www.ncbi.nlm.nih.gov/sra/docs/sra-cloud-based-taxonomy-analysis-information-table/)
   for analyzed and identified spots, unaligned-only status, analysis dates,
   and available database/parser versions. Snapshot query time, table schema,
   taxonomy version, SQL and job provenance. The tables change over time.
2. Select and document a comparable non-overlapping representation before
   scoring. `total_count` includes descendants, so summing ancestor and
   descendant rows double-counts. For example, evaluate disjoint taxa at a
   chosen rank with unresolved assignments retained separately, or propagate
   `self_count` through a pinned taxonomy to disjoint bins. Handle missing ranks,
   absent taxa, zero denominators and unclassified reads explicitly. Normalize
   consistently and retain analyzed/identified coverage; an absent STAT profile
   is unknown, not a zero profile. Do not present STAT k-mer counts as directly
   measured organism abundance or as evidence that the query is present.
3. Compare positive and candidate vectors with a documented metric and rank,
   for example weighted Jaccard or Jensen–Shannon distance after valid
   normalization. Evaluate rank and quality sensitivity before choosing one.
   Record the nearest positive runs, shared taxa and contributions to the
   score, together with profile coverage and versions. Where analyses are
   unaligned-only or database versions differ, flag the comparability limit.
   Use a scalable sparse/indexed or batched design; avoid a full pairwise
   matrix and estimate BigQuery bytes scanned and charges before execution.

STAT describes the taxonomic signal in a run, not the taxonomy of the query
hit. Host-dominated samples, different sequencing methods, low classification
and reference bias can make two related environments appear dissimilar or
unrelated runs appear similar. Report missing and low-quality profiles separately.

## Evaluation and downstream search

Evaluate the two rankings separately and report their overlap; retain the
reason and supporting positive runs for each candidate. If a combined ranking
is considered, document its rule and weights, and evaluate it separately.
Use a held-out evaluation grouped by BioSample or BioProject, so closely related
runs do not appear in both training and test sets. Where possible, compare
with held-out older hit runs against the eligible older population and report
recall at a stated search budget, candidate count, and uncertainty by group.
Known positives are an incomplete, biased set: recovery is not a measurement of
all true positives, and unknown runs must not be treated as confirmed negatives.
Inspect high-ranked examples and use an explicitly selected background sample
to assess bias. Keep cross-query and within-study sensitivity analyses separate.

After a candidate budget and search parameters are explicitly agreed, validate
current contig availability, reuse existing LOGAN BLAST databases, and run
TBLASTN on selected full contigs. Record complete alignment rows, run-to-contig
relationships, database provenance, genetic code, search space and failed or
unavailable runs. Extract matching full contigs from the validated databases.
Searching a ranked subset does not establish absence elsewhere in v1.2; different
per-run database sizes also affect E-values unless the search space is handled
consistently and recorded. Do not merge search outputs with different settings.

## Decisions and resources needed before execution

- Exact query path, accepted hit source and criteria, including whether the
  existing S. fiordicum evidence is relevant; the intended release/assembly
  definition of “not in v1.0.”
- Metadata snapshot and description fields, similarity methods, taxonomic rank,
  quality rules, evaluation grouping, ranking or selection budget, and
  downstream TBLASTN parameters. These are choices for review, not defaults.
- Explicit VAST paths for inventory, output, caches and temporary work;
  credentials, billing project and spending limit for BigQuery. Check existing
  copies, source sizes, free space, estimated retained and peak space, and
  BigQuery dry-run bytes before any bulk work. Record permissions and expected
  retention. Estimate total file count across all stages, including worker logs
  and cached per-run databases; obtain explicit approval before an operation
  expected to create thousands of files. Prefer consolidated tables and bounded
  partitions when practical, without changing the agreed scope.

No inventory, similarity ranking, successful BigQuery data query or sequence
search has been executed as part of this plan. On cbbdev12, renewed Google
credentials successfully read the STAT table metadata. A subsequent dry-run
query using the configured project `research-sra-cloud-pipeline` failed because
the account lacks `bigquery.jobs.create` in that project. This does not establish
which project should be used or whether the account can query table data once
job creation is granted. NCBI also documents Athena, but that route has not
been verified in this session.
