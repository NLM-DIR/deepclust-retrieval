# Finding proteins and their source DNA through representative clusters

The same search idea applies to DeepClust, MGnify, LOGAN and NCBI's ClusteredNR: search a set of cluster representatives, retrieve the members of promising clusters, and search those members against the query. The last step assigns a score to each member; it is what turns a cluster member into a reported query hit. The member's identifier can then be used to look for its original nucleotide record.

The four sources provide different files and identifier systems. A DeepClust cluster is not an MGnify90 cluster, even when they contain related proteins. NR is also an important distinction: **ClusteredNR** supplies protein cluster representatives and membership, while **NR** supplies nonredundant protein sequences and accessions. A direct search of NR is a separate search, not cluster expansion.

## The shared workflow

```mermaid
flowchart LR
    Q[Query protein FASTA] --> R[Search every representative volume]
    R --> H[Select representative hits]
    H --> C[Retrieve members of selected clusters]
    C --> P[Retrieve complete member proteins]
    Q --> S[Search retrieved members against query]
    P --> S
    S --> M[Map retained protein IDs to source DNA]
    M --> N[Retrieve complete nucleotide records]
```

1. **Search the representatives.** Run the query against all volumes of the chosen representative database, using the same search settings across volumes. Combine the completed results. A hit identifies a cluster worth investigating; its alignment describes the representative, not every protein in its cluster.
2. **Expand the selected clusters.** Use each representative's exact identifier as a cluster key. Retrieve the member identifiers and preserve the representative–member relationships. Fetch each cluster once even if it was selected by more than one query.
3. **Retrieve complete protein sequences.** Look up the members in the source's sequence store. Write a protein FASTA and retain the member IDs and their cluster relationships. Report missing sequences instead of silently substituting another accession or release.
4. **Search the members.** Search the retrieved proteins against the original query or queries. Use the resulting member alignments, rather than the representative's score, to decide which proteins meet the requested criteria. Record whether every retrieved member was searched against every query or only against the query that selected its cluster; these choices can produce different results.
5. **Map proteins to DNA.** Use the official relationship for the protein's source to identify its original nucleotide record or records. One protein can have several source occurrences, and several proteins can come from the same contig. Preserve that many-to-many mapping, exact accession versions and evidence.
6. **Retrieve nucleotide sequences.** Obtain the complete original contig or other explicitly identified source record, not just the protein-coding region. Report unresolved mappings and downloads separately from successful records. Reuse compatible shared caches where available.

The main outputs are the representative search rows, cluster membership, member-protein FASTA, member-search rows, protein-to-nucleotide mapping, nucleotide FASTA and a report of unresolved records. A FASTA record and a mapping row serve different purposes: the mapping explains which proteins belong to which nucleotide sequence, including cases where a record is shared.

### A concrete MGnify example

For the two-query `q.faa` search described in this project, the representative search returned **13 alignment rows**. Those selected clusters contained **157 distinct protein members**. Searching those members against both queries returned **68 alignment rows**, corresponding to **68 distinct target proteins** in this particular result: 66 rows for S_EVE and two for I_EVE. The other 89 retrieved members did not produce a reported alignment under those settings. The representative and member searches used an E-value threshold of 10, so these are permissive hits, not 68 established homologs.

The later S_EVE tree used a separate motif rule at master positions 116–119. Two new MGnify proteins passed that rule. Lack of alignment coverage at the motif positions is not proof that the full protein lacks the motif or that the original search hit is false. I_EVE was retained as a query by explicit request, even though its alignment to S_EVE does not cover those positions. See the [alignment guide](../alignments/S_fiordicum_EVE_full_pairwise/mgnify/README.md) for that analysis; its motif rule is not a general search filter for the four databases.

## Search settings and what they mean

Use the same query sequences and explicit settings throughout a search: program and version, sensitivity, E-value threshold, reporting limits, ranking behavior, thread count, database release and output location. Retain the standard 12 tabular alignment fields together with query length, subject length, query coverage and subject coverage. Do not silently add a coverage cutoff. For example, an alignment row is an alignment or HSP; it is not automatically a distinct protein, cluster, genome or nucleotide record.

DIAMOND E-values depend on the statistical database size. A single representative volume and a small member subset are not the size of the full collection. Set and record the intended effective database size for each stage; using the same full-collection size across comparable searches helps make the reported E-values interpretable. It does not make DIAMOND and NCBI BLAST scores identical, or make searches of different sequence collections equivalent.

Searching representatives is efficient, but a cluster can contain a member that matches the query even when its representative does not. Such a cluster will not be expanded by this route. A direct search of every full-database volume is an **optional, independent comparison** when the user requests it and the database is available. It can measure missed and extra reported hits for that query and those settings. Do not patch together outputs from different runs or claim that the representative route is exhaustive without that evidence.

## DeepClust

DeepClust brings together proteins from several contributing collections. Its representative BLAST database and all-member database are separate assets; the same protein may also occur in a source-specific collection such as MGnify or NR.

**Representative search and expansion.** Search the configured representative BLAST volumes, for example with [`scripts/deepclust/search/search_diamond_shards.py`](../scripts/deepclust/search/search_diamond_shards.py). The hit's representative ID is the cluster key. [`LOGAN.expand_diamond_hit_clusters.py`](../scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py) uses the DeepClust cluster index and member-sequence Parquet to retrieve the selected clusters and their full amino-acid sequences. It retains the original hit fields and cluster/member identifiers. The index points to candidate Parquet row groups; an index lookup or representative hit alone is not a member alignment.

**Member search.** Search the expanded sequences against the original query. The representative evaluation workflow calls [`refine_expanded_hits.py`](../scripts/deepclust/search/refine_expanded_hits.py) for this step; see the [procedure and configuration](../scripts/deepclust/README.md#evaluate-representative-search-plus-expansion). Preserve the original representative search, expansion and member re-search as separate results.

**Protein-to-DNA mapping.** DeepClust member IDs carry source information, so mapping must go back to the relevant provider. For example, use MGnify metadata for a `Mgnify_` ID and NCBI's official protein links for an `NR_` ID; do not use one provider's mapping table for another provider's IDs. The mixed-provider [`scripts/deepclust/retrieval/retrieve_nucleotides.py`](../scripts/deepclust/retrieval/retrieve_nucleotides.py) accepts protein IDs and explicit provider/cache configuration. Its [workflow guide](workflow.md#protein-ids-to-nucleotide-fasta-in-one-command) explains the supported sources and outputs. Some sources provide a whole original scaffold, others a viral region or an original read; retain the record type and unresolved cases.

## MGnify

The MGnify 2026_07 workflow uses **MGnify90** representatives and three separate release assets:

| Asset | Purpose |
|---|---|
| `mgy_clusters.fa.gz` | Representative protein sequences, used to construct the searchable representative database. |
| `mgy_cluster_seqs.parquet` | Representative-to-member identifiers. |
| `mgy_protein_sequences.parquet` | Full MGnify protein identifiers and amino-acid sequences. |

Search the representative database, then use the membership Parquet to retrieve every member of the selected clusters. Use the full protein-sequence Parquet to obtain their sequences and re-search that selected set. The full Parquet is a sequence table; it does not need to be converted into a full-release BLAST or DIAMOND database for this hierarchical workflow. [`search_selected_clusters.py`](../scripts/deepclust/providers/mgnify/search_selected_clusters.py) implements batch expansion and re-search. Its standard behavior associates members with the query that selected their representative; when every member must be searched and reported against every query, use a workflow that explicitly preserves all such cross-query hits.

For nucleotide mapping, query the MGnify protein-to-scaffold metadata by the exact `MGYP` ID. The current 2026_07 two-table SQLite copy supports read-only batch lookups, but its full integrity/publication receipt remains pending; a successful diagnostic query does not replace that receipt. A link supplies source contig, assembly, length and pipeline information, not the DNA itself. Pipeline 5 analyses can provide an exact contig; older compatible analyses may require the processed assembly. Retrieve the full matching record and preserve multiple links and unresolved cases. Historical assembly-only matches are not complete contig mappings. The [MGnify database guide](mgnify-database-structure.md) gives the release assets, cache and lookup details.

## LOGAN

LOGAN assembles public Sequence Read Archive (SRA) datasets into nucleotide
contigs and unitigs. Its scope is much broader than a curated microbial genome
collection: the input includes human-associated and nonhuman-associated samples,
including metagenomic, metatranscriptomic and transcriptomic experiments. The
original release assembled contigs for about 26.8 million accessions from the
SRA snapshot through 10 December 2023. That is the overall nucleotide-release
coverage, not a count of nonhuman samples or proteins. The publisher's separate
v1.2 nucleotide release extends the snapshot through December 2025. The c1.0
protein collection does not comprehensively cover the additional 2024–2025 SRA
runs in v1.2. The publisher's protein page does not specify a matching v1.2
protein collection. See the publisher's
[v1 statistics](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.md)
and [v1.2 statistics](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md).

### LOGAN releases and protein compatibility

| Release | SRA coverage and nucleotide data | Protein implications |
|---|---|---|
| **v1.0** | The original snapshot was taken on 10 December 2023. LOGAN assembled unitigs and contigs for approximately 27.3 million and 26.8 million runs, respectively. | The published LOGAN protein predictions and LOGAN50 clusters were made from these original **c1.0 contigs**. Their identifiers and coordinates refer to that assembly. |
| **v1.1** | Released 29 January 2025. The authors recomputed the v1 contigs to correct two Minia bugs: some contigs looped through sequence two or three times, and some graph tips and bubbles were not removed properly. The unitigs and the 2023 SRA cutoff did not change. | The recomputed contigs can differ in sequence, length, numbering, and gene boundaries. A v1.0 protein identifier is not an established exact coordinate in a v1.1 contig with the same run and contig number. |
| **v1.2** | Released 21 April 2026, adding unitigs and contigs for nearly all 2024–2025 SRA runs, with a 31 December 2025 cutoff. The publisher reports approximately 37.4 million runs with contigs. | The published protein page describes predictions from **v1.0**, not a corresponding complete v1.2 protein or cluster release. In particular, the local c1.0 LOGAN50 database cannot cover proteins found only in newly added runs. |

The v1.1 release notes describe recomputing contigs from the original v1
material; this does not mean that the underlying SRA experiments were newly
sequenced. The v1.2 changelog describes adding later accessions; it does not
state that all earlier runs were reassembled again. Sources: [v1](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.md), [v1.1](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.1.md), [v1.2](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md), and [protein datasets](https://github.com/IndexThePlanet/Logan/blob/main/Proteins.md).

The published `c/` contig location is the current collection, whereas the
authors moved the original v1 contigs to `c1.0/` when v1.1 was released. The
v1.1 notes described that older location as temporary; check availability for
each required run. For an original LOGAN50 protein, retrieve its original c1.0
contig where available. If only a later assembly is available, a shared SRA run
or matching contig number does not prove that the sequence or coordinates are
the same. A sequence-based mapping to the newer assembly must be validated and
reported as a mapping, including any missing or ambiguous matches.

The absence of a documented v1.2-wide protein catalogue does not mean that the
v1.2 nucleotide assemblies contain no genes. Searching those assemblies for
proteins requires an appropriate nucleotide or translated search, or a separate
gene-calling and clustering workflow; those results are not automatically
members of the published v1.0 LOGAN50 clusters.

### Rechecking v1.0 proteins on current contigs

The purpose is to determine whether a protein predicted from an original v1.0
assembly is supported by the updated LOGAN contigs, recover a continuous ORF
where one can be predicted, and show how the protein and its source contig
changed. This is useful because the corrected assembly can change contig IDs,
remove repeated sequence, and change or split an apparent coding region.

[`revalidate_current_contigs.py`](../scripts/deepclust/providers/logan/revalidate_current_contigs.py)
accepts a protein FASTA whose LOGAN IDs encode their SRA runs, a FASTA of the
original c1.0 contigs, and a tab-separated `protein_id`, `contig_id` mapping.
All paths, software, source URL, task count, BLAST settings and thresholds are
supplied in an external JSON configuration. Proteins sharing a run are searched
together. Each worker streams the current run assembly in bounded contig
batches; neither full assemblies nor BLAST databases are stored on disk.
Start from [`logan-revalidation.example.json`](../config/logan-revalidation.example.json)
and replace every path and setting with the intended inputs and outputs. The
protein ID must have the form `SRR..._contig_protein`, `ERR..._contig_protein`
or `DRR..._contig_protein`. The mapping must identify the original full contig
for each input protein; do not infer the newer contig from its old number.

A task runs `python scripts/deepclust/providers/logan/revalidate_current_contigs.py --config CONFIG --task
TASK_ID`, where task IDs run from 1 through the configured `tasks`. Run tasks
with explicit resource limits and concurrency. After all tasks exit, run
`python scripts/deepclust/providers/logan/revalidate_current_contigs.py --config CONFIG --merge`. The merge checks
completion markers and marks proteins from incomplete tasks as `worker_failed`;
an exited task alone does not prove successful processing.

Translated BLAST compares the original proteins with current nucleotide
contigs. A candidate must meet the configured per-alignment identity and query
coverage thresholds. Selected full contigs are streamed a second time, and
Prodigal predicts continuous ORFs on those contigs. A same-strand overlapping
ORF is retained when its BLASTP alignment to the original protein also meets
the configured identity and protein-coverage thresholds. All qualifying
contig/ORF combinations are reported; multiple combinations are labeled
ambiguous. Proteins with no qualifying match or no qualifying ORF are reported
explicitly. The pipeline does not infer that a gene crosses a contig boundary
or reconstruct a protein across one.

The final outputs are protein and full-contig FASTAs and a tab-separated
mapping/status table. The table includes original and new IDs, protein and
contig lengths, BLAST alignment identity, alignment length, query coverage and
coordinates, plus predicted ORF coordinates and strand. Contig comparison
values describe the best single local BLASTN alignment, not necessarily the
entire contig or a global alignment. Protein-coverage values likewise refer to
the best reported local alignment. BLAST searches of bounded contig batches
have batch-dependent E-values; the configured identity and coverage filters,
not comparison of E-values across batches, determine reported candidates.

Each task writes three worker outputs and a completion marker. The explicit
merge operation checks that every input protein is represented, then produces
the three final files and deletes the worker outputs and markers, including any
existing files belonging to incomplete tasks. Obtain the required deletion
authorization before running it. Run and worker failures are recorded in the
final status table; a completion marker alone does not establish that every run
succeeded. Preserve logs and runtime configuration according to the applicable
retention instructions. This
workflow uses the `c/` collection as currently published; record the source
and date, and do not infer that a shared contig number identifies the same
sequence as c1.0.

We compared exact SRA accession strings in the publisher's v1 and v1.2
statistics Parquet files, retaining an accession only when its recorded
`seqstats_contigs_nbseq` was greater than zero. The v1 file contained
26,556,735 such accessions and the v1.2 file 37,290,916: **26,424,007** were
in both positive-count sets, **132,728** only in v1's positive-count set, and
**10,866,909** only in v1.2's positive-count set. The v1 file had 712,575
rows with a missing count; v1.2 had 701,117 missing and 132,708 zero counts.
These are comparisons of recorded positive counts, not proof that an accession
with a missing count has no contigs in that release. Source files:
[v1 statistics Parquet](https://s3.amazonaws.com/logan-pub/stats/logan-seqstats.parquet)
and [v1.2 statistics Parquet](https://s3.amazonaws.com/logan-pub/stats/logan-seqstats-contigs-v1.2.parquet).

For the protein collection, the publisher ran Prodigal on the **c1.0 contigs**
and separated the predictions into human-associated and nonhuman-associated
files. It clustered proteins marked complete by Prodigal at 50% identity with
MMseqs2; LOGAN50 supplies one representative for each resulting cluster. The
full protein FASTAs also contain the underlying protein records, which can be
retrieved through the cluster mappings. As published, the compressed full
human and nonhuman protein FASTAs are approximately 283 GiB and 1.8 TiB,
respectively; the corresponding complete-protein representative files are
approximately 5.5 GiB and 253 GiB. The publisher's protein page does not state
a total number of records in those full FASTAs, so their combined protein count
is not established here. See [LOGAN protein datasets](https://github.com/IndexThePlanet/Logan/blob/main/Proteins.md).

Our local **nonhuman LOGAN50 representative** BLAST build processed
3,009,464,616 source records. It accepted **3,009,461,468 representative
proteins** and rejected 3,148 invalid records, recorded separately. The accepted
proteins contain 344,832,472,719 amino-acid residues and are distributed across
122 independently searchable physical BLAST shards. These are representative
counts, not counts of every predicted LOGAN protein or distinct species. The
separate human-associated representative set is not included in this local
nonhuman count. The source FASTA counts are from the local build's
`logan50_c1.0_nonhuman.filter_counts.tsv` receipt.

LOGAN proteins are computational gene predictions from assembled reads. The
source SRA run and its sample description provide provenance, but do not by
themselves establish the organism of an individual predicted protein or its
function. Search representatives first, retrieve all members of selected
clusters, and re-search those members before interpreting individual hits.

Human-associated and nonhuman-associated proteins and their mapping files are separate cohorts. Use the matching cohort and release at every stage.

**Representative database.** Search a completed sharded protein BLAST database built from the chosen LOGAN50 representative archive. The nonhuman archive is `logan50_c1.0_nonhuman_complete.fa.zst`. The original direct build encountered malformed FASTA records, so the filtered rebuild streams records through a filter, sends rejected records and their reasons to separate files, and builds 4 GB BLAST volumes from accepted sequences. It accepts nonempty uppercase amino-acid records using `ACDEFGHIKLMNPQRSTVWYBXZJUO`, with at most one terminal `*`. It does not silently repair invalid records. The nonhuman source archive was deleted after the database was built; the human representative archive remains separate. The unfiltered streaming builder and its explicit arguments are in [`build_representative_blast.sh`](../scripts/deepclust/providers/logan/build_representative_blast.sh).

The completed nonhuman rebuild has **122 independently searchable physical shards**. Filtering counted 3,009,464,616 source records, accepted 3,009,461,468, and saved 3,148 rejected records separately. The per-shard `blastdbcmd -info` counts sum to the accepted total; `blastdbcheck -ends 1` passed on every shard. This is a sampled integrity check, not a full scan of every sequence. Aggregate BLAST metadata reports the accepted count as -1,285,505,828, consistent with signed 32-bit overflow, and sampled accession lookups through the aggregate alias failed. **Do not search or perform lookups through that aggregate alias.** Use the physical shard prefixes in `volumes.txt`. No sequence rebuild was needed.

Two additional BLAST aliases, `group01` and `group02`, each combine 61 physical
shards without copying the sequences. Their counts are 1,510,512,620 and
1,498,948,848, respectively, and add to the accepted total. `blastdbcmd -info`
and one accession lookup per group succeeded. These checks do not validate every
lookup or a full search. They provide two manageable alias targets, not a fixed
single aggregate alias. Use the physical shards for searches, as requested; the
group aliases are recorded here as historical validation, not the search default.

**Cluster members and proteins.** A representative hit identifies the cluster. LOGAN publishes both cluster-to-protein and protein-to-cluster mappings, as well as full protein FASTA files. Use the cluster-to-protein mapping to list members and the matching protein sequence store to retrieve their amino-acid sequences. The publisher's indexed lookup script can retrieve selected cluster blocks; use the corresponding index and compressed file from the same cohort. Its output must be interpreted with the publisher's file format in mind. Re-search the recovered member proteins against the query and retain their own alignment scores.

For the nonhuman cohort, the relevant published filenames are:

- `logan50_c1.0_nonhuman_complete_cluster-to-protein.tsv.zst` and `logan50_c1.0_nonhuman_complete_cluster-to-protein.index.tsv`: representative-to-member mapping.
- `logan_c1.0_nonhuman_proteins.fasta.zst` and `logan_c1.0_nonhuman_proteins.index.tsv`: source protein sequences grouped by cluster.

With these matching files available locally, the publisher's script accepts a cluster identifier and the explicit paths to its index and compressed data:

```sh
sh "$QUERY_ZST" \
  "$LOGAN_DATA/logan50_c1.0_nonhuman_complete_cluster-to-protein.index.tsv" \
  "$LOGAN_DATA/logan50_c1.0_nonhuman_complete_cluster-to-protein.tsv.zst" "$CLUSTER_ID"

sh "$QUERY_ZST" \
  "$LOGAN_DATA/logan_c1.0_nonhuman_proteins.index.tsv" \
  "$LOGAN_DATA/logan_c1.0_nonhuman_proteins.fasta.zst" "$CLUSTER_ID"
```

The first query returns membership rows; the second returns the cluster's FASTA records. For a batch, retrieve a selected cluster only once and retain the relationship between each query and the cluster it selected. Compare the retrieved protein IDs with the membership rows and report missing records.

The same indexed data are available from `https://s3.amazonaws.com/logan-pub/p/`.
The two indexes are small enough to cache separately: the nonhuman protein index
is 2,171,903 bytes and the nonhuman cluster-to-protein index is 460,706 bytes in
the observed source release. Each index row gives the first key in a compressed
frame and its byte offset. For a cluster ID, locate the rightmost index key no
greater than it; the next offset, or the source object length for the last frame,
defines the required compressed byte range. Merge requests for clusters in the
same frame, fetch that frame using an HTTP `Range` request, verify `206`, the
`Content-Range` and the source object's identity, then decompress and select the
exact cluster ID. The publisher's `query_zst.sh` implements the corresponding
lookup for local files; it does not itself retrieve remote byte ranges.
Although the mapping filename ends in `.tsv.zst`, an inspected nonhuman frame
used spaces between the cluster and protein IDs; parse the two fields as
whitespace-separated, and do not assume tab characters. One sampled selected
cluster yielded the same single member ID from the mapping and protein frames;
this does not validate the other selected clusters.

For the S_EVE/I_EVE LOGAN representative search, the verified 168 alignment rows
select 139 distinct clusters. Their indexes identify 129 protein frames and 124
membership frames, about 4.78 GiB and 7.08 GiB compressed respectively. These
are estimates for the selected ranges, not a completed retrieval. Cache the
indexes in the shared LOGAN protein-index location, retain the source identity
and requested offsets, and avoid downloading either full archive merely to fetch
these clusters. Validate the exact representative-to-member mappings against
the IDs and full sequences extracted from the corresponding protein frames;
report any missing records. Search every recovered member against both query
proteins using the specified settings, preserving raw hit fields. A representative
hit does not itself establish a member hit.

These are large assets; availability of the representative archive does not imply that the full membership and protein stores are already local. Do not claim cluster expansion is complete until the needed mappings and sequences have actually been recovered. The [publisher's indexed lookup script](https://github.com/RolandFaure/zstd_block_compress/blob/master/query_zst.sh) shows the supported file interface; use the appropriate published index for each file.

**Source contigs.** LOGAN50 protein IDs encode an SRA run, contig number and protein number. [`retrieve_logan50_contigs.py`](../scripts/deepclust/providers/logan/retrieve_logan50_contigs.py) groups exact IDs by run, uses the corresponding original **c1.0** contig collection, reuses or constructs the shared nucleotide BLAST database, and extracts full matching contigs with `blastdbcmd`. Do not substitute a same-named contig from the later `c/` assembly: its sequence and coordinates can differ. Keep the protein-to-contig relationship in the output; the FASTA alone does not represent every protein association.

When explicitly requested, the same script's `--stream` mode reads each original
c1.0 compressed run archive over HTTPS and decompresses it as a stream. It saves
only selected full contigs to a resumable SQLite checkpoint, then writes one FASTA
and a protein-to-contig table. It checks source response length, selected IDs,
and records the source ETag; it does not write the downloaded archive or build
per-run databases. Supply `--cache`, `--checkpoint`, `--fasta`, and `--mapping`
explicitly, and provide exact LOGAN protein IDs on standard input. This mode is
for a user-authorized streaming retrieval; the default remains the shared BLAST
cache workflow. A partially completed checkpoint is not a completed FASTA.

## ClusteredNR and NR

NCBI's ClusteredNR BLAST database uses representative accession versions as cluster identifiers. Its companion SQLite data and [NCBI's cluster tools](https://blast.ncbi.nlm.nih.gov/doc/blast-news/2023-BLAST-News.html#clusterednr-database-on-blast) list the members for a representative. Preserve accession versions; a metadata table may have multiple taxonomy rows for a representative–member pair, which are not necessarily separate proteins.

Search ClusteredNR representatives, retrieve member accession versions for the selected clusters, and fetch the corresponding complete sequences from the selected NR release. Then search those member sequences against the original query. [`clustered_nr_compare.py`](../scripts/deepclust/search/clustered_nr_compare.py) coordinates representative and direct NR searches with a subsequent expansion and comparison; that full comparison is optional and its end-to-end workflow remains under validation. A direct full-NR search is useful when explicitly requested, but it is not required merely to obtain the hierarchical result.

For source DNA, an NR protein accession can have more than one official nucleotide occurrence, especially for identical nonredundant proteins. Use NCBI's `coded_by` information and official Identical Protein Group (IPG) relationships, with ELink where appropriate; retrieve complete nucleotide accession/version records and preserve every supported mapping. Where the NIH internal route is authorized and available, the project also documents IPG and ID–GLink–ID mapping. A protein with no returned mapping, a suppressed protein, a failed request and a missing nucleotide sequence are different outcomes. The [NR source guide](providers.md) and [mixed-provider workflow](workflow.md#protein-ids-to-nucleotide-fasta-in-one-command) describe the public retrieval path.

## Reading a result and reporting limits

A useful report says how many representative rows and distinct clusters were selected, how many member accessions and full protein sequences were retrieved, how many query–member alignment rows were reported, and how many distinct proteins those rows represent. It then reports mapped proteins, distinct nucleotide records, multiple occurrences and unresolved cases. State whether the figures count rows, accessions, distinct complete sequences or contigs; these units are not interchangeable.

Keep release names and original IDs with the results. If the nucleotide source has changed or an official mapping is unavailable, report that limitation rather than inferring a parent from a similar sequence. When comparing with a separate full search, report the query, database releases, settings and both directions of the difference. A missing reported alignment is not proof that no homolog exists.
