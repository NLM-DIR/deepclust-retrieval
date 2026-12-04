# Comparing representative and full protein searches

This document describes the same evaluation for clustered protein databases: search their representatives, expand selected clusters, re-search the members, and compare the result with a direct full-database search. The comparison measures what the representative route recovers for a particular query and search configuration.

## Database sources

| Source | Representative search | Cluster expansion | Full search | Status |
|---|---|---|---|---|
| DeepClust | DeepClust representative BLAST database | DeepClust member/cluster index and sequence Parquet | DeepClust full-member BLAST database | Existing workflows; see [evaluation procedure](../scripts/deepclust/README.md#evaluate-representative-search-plus-expansion) |
| ClusteredNR / NR | ClusteredNR representative BLAST database | ClusteredNR SQLite membership metadata; retrieve member protein sequences from NR | Full NR BLAST database | Workflow requested; implementation pending |

Additional databases can follow the same stages when their representative sequences, cluster memberships, member sequences, and full searchable database are available. Record each source release: a representative database, its membership metadata, and a full database may have different release dates.

## Common procedure

1. **Prepare one query and configuration.** Supply the query FASTA, database paths and releases, executable versions, farm resources, and output directory explicitly. Specify sensitivity, E-value, hit and HSP limits, ranking behavior, and any other relevant DIAMOND options. Do not silently apply coverage filters. Retain the standard 12 alignment columns plus `qlen`, `slen`, `qcovhsp`, and `scovhsp`.
2. **Search representatives.** Search every representative database volume and validate completion of every shard before merging the results. Selected representative hits identify the clusters to expand. Their alignment scores describe the representatives, not their members.
3. **Expand hit clusters.** Retrieve the membership of every selected cluster and the full amino-acid sequence of each listed member. Preserve the representative-to-member relationship and report missing membership or sequence records. Use batch operations and consolidated files rather than a file per protein.
4. **Search expanded members.** Re-search the original query against the retrieved member sequences using the agreed search sensitivity, cutoff and output fields. Retain every reported member hit; do not assign the representative's score or E-value to its members.
5. **Search the full database independently.** Search every full-database volume with the same query, sensitivity, cutoff and output fields. Confirm that every shard completed successfully before merging. Do not patch a full result with hits from a different run.
6. **Compare results.** For each query, report hits common to both routes, full-search-only hits, and expanded-member-only hits. Preserve the raw accession-level comparison and separately compare complete protein sequences when different accessions may represent the same sequence. An unreported alignment is not evidence that no alignment exists; report unresolved retrievals and search limitations.
7. **Record provenance.** Retain query identity, database and membership release information, executable and settings, complete shard receipts, expansion coverage, retrieved FASTA, search outputs, unresolved IDs, comparison counts, and runtime/resource measurements.

## Search-space size

DIAMOND E-values depend on the search-space size. A volume or a selected-member subset is smaller than its full database, so using its native size changes the E-value for the same alignment. Choose and record the effective database size for each stage before running. For the requested ClusteredNR comparison, use the total residue count of the selected full NR release as `--dbsize` for all three searches. This keeps the statistical search-space setting consistent; it does not make the sequences or search heuristics identical.

The existing DeepClust audit normally searches each original database with that database's full residue count and re-searches expanded members with the full-member database count. These choices must be reported rather than assumed to be identical to a ClusteredNR run.

## DeepClust

The existing workflow uses [`search_diamond_shards.py`](../search_diamond_shards.py) for the representative and full-member searches and [`LOGAN.expand_diamond_hit_clusters.py`](../scripts/deepclust/search/LOGAN.expand_diamond_hit_clusters.py) for expansion. [`evaluate_representative_search.py`](../scripts/deepclust/search/evaluate_representative_search.py) can evaluate completed searches; its member-refinement step runs [`refine_expanded_hits.py`](../scripts/deepclust/search/refine_expanded_hits.py) to score expanded proteins against the original query. See the [detailed evaluation procedure](../scripts/deepclust/README.md#evaluate-representative-search-plus-expansion) for its inputs, validation, and limitations.

## ClusteredNR / NR

The planned workflow will search the ClusteredNR representative database and query its companion SQLite metadata only for the hit representatives. The metadata lists member accessions and can contain multiple taxonomy rows for the same representative–member pair; expansion should retain each pair once. Retrieve listed members from the selected NR release and report records that are not available there. Identical-sequence accession aliases can be investigated through IPG when needed; they must not be silently assumed to be distinct sequences.

The intended comparison uses DIAMOND `--ultra-sensitive` and E-value `0.01`, with up to 50 full-NR shard jobs running concurrently, eight CPU slots per job and a seven-day limit. Actual paths, scheduler settings, reporting limits, and search-space size must be supplied and recorded for each run. The ClusteredNR workflow has not yet been implemented or validated; no results are claimed here.

## Interpreting differences

A full-search hit can be absent from the representative route because its cluster's representative was not selected, its membership or sequence could not be retrieved, or its re-search did not report a qualifying alignment. Conversely, an expanded-member hit can be absent from the direct result because of differences in search space, heuristics, reporting limits, database releases or identifiers. Preserve evidence for each stage before attributing a cause. The comparison is specific to the query and settings; it does not establish a general sensitivity or biological accuracy for the database.
