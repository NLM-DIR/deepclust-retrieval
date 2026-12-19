# How the island caller works

An island is a maximal run of non-housekeeping genes containing at least one defense seed. Its length counts genes, including every seed and excluding both flanking housekeeping genes. A new seed inside an existing block can change the label on its closing row without changing its length.

This implementation uses arCOG assignments and DefenseFinder calls. The broader defense-island concept is described by [Makarova et al. (2011)](https://doi.org/10.1128/JB.05535-11). The rules below describe this implementation and its example settings.

## 1. Establish gene order

* **Local DNA.** Read the first token of each FASTA header as the contig ID. Reject duplicate or empty records. Run Pyrodigal in metagenomic mode using only translation-table-11 models. Assign each predicted protein and locus tag the ID `contig_order`. Leave the assembly blank.
* **NCBI nucleotide.** Fetch the full versioned GenBank record with EFetch and save the nucleotide FASTA. Keep CDS features with a protein ID. Reuse their native translations, accession, locus tag, strand and product. Use the assembly cross-reference when present. If no CDS has a protein ID, predict all genes as for local DNA. A missing translation in a retained CDS is an error. Coordinates are the outer bounds of the feature, so a multipart CDS is represented by a single interval.
* **Saved annotations.** Require a tab-delimited header with `contig_id`, `gene_order`, `protein_id`, `locus_tag`, `assembly`, `start`, `end`, `strand` and `product`. The assembly field may be blank and must be consistent across the file. The protein FASTA must contain exactly one entry for every distinct protein ID.

Order each contig by increasing start and then end. Number genes from 1. Saved annotations must already follow this order. Coordinates are 1-based and inclusive on both strands. The topology flag controls island grouping only. It does not change ORF prediction.

## 2. Prepare the two protein inputs

Write `proteins.faa` with one sequence per distinct protein ID. Build a protein database with `makeblastdb -parse_seqids`. Read it back with `blastdbcmd` and check every ID and sequence. IDs must be compatible with BLAST's sequence ID parser.

Write `ordered.faa` with one record per locus in genomic order and IDs of the form `contig_order`. Two different loci can encode the same protein. They share a profile search result but can have different DefenseFinder calls.

## 3. Detect complete systems

Run DefenseFinder in `gembase` mode on the ordered FASTA with the local model directory, coverage 0.4 and four workers in the example configuration. The workflow uses the `hit_id` column of the resulting **genes** table. It checks replicon and protein length, then collapses repeated assignments to the same locus. Individual HMM matches alone do not count as system calls.

Search context matters. The same protein can have different E-values when searched as part of a larger batch. A change in recognized system membership can change seed marks or remove a housekeeping boundary.

## 4. Assign arCOG domains with PSI-BLAST

Read aligned FASTAs from the ZIP in the order given by `arcog.lst`. Each search uses one CPU. The example permits four concurrent jobs. Results are assembled in list order regardless of completion order.

1. Use the ungapped first sequence as a consensus query. If the alignment contains more than two rows, also run PSI-BLAST with `-in_msa`, `-ignore_msa_master` and threshold 9. Each search uses the fixed input and the default single iteration. Pool both sets of high-scoring segment pairs (HSPs).
2. For consensus length *L*, the final threshold is **T = evalue × (300 / L)^q300**. The example uses `evalue = 0.0001` and `q300 = 2`. The preliminary limit is **P = T × 10^prun**, with `prun = 3`. Ask BLAST for E ≤ 10P and retain E ≤ P. The example passes `-dbsize 20000000`, `-seg no`, `-comp_based_stats d` and a target cap of `2 × maxb` (200,000). BLAST may report that it uses standard composition statistics for the profile search.
3. Group by profile and protein. Greedily select HSPs from highest bit score down. Both start coordinates must increase together. Reject a pair if the overlap on either sequence exceeds 0.25 of the shorter corresponding span. Trim accepted overlaps in proportion to bit-score density and rescale the affected HSP scores. If successive start-to-previous-end distances exceed 1,500 residues on either sequence, retain the strongest segment in that chain. Remove overlapping alternatives and repeat for additional copies.
4. For each path, sum segment bit scores and retain the smallest E-value, bounded below by 10⁻²⁰⁰. Add 2 to the match code for an incomplete profile and 1 for an incomplete protein. A side is incomplete if coverage is below 0.75 or its largest terminal or internal gap exceeds the smaller of 60 residues and half the shorter sequence length. Save path scores to one decimal place and E-values to three significant digits. Retain paths with code ≤ 3 and rounded E ≤ T.
5. Rank candidates per protein by decreasing score, increasing match code and decreasing aligned protein length. Reject a candidate when its overlap with a retained path exceeds 0.333 of the shorter aligned protein length. Sum intersections of the actual segments when calculating overlap.
6. In mode 0, project unaligned profile ends and internal gaps onto the protein for codes 0 and 1. Limit end extension to available residues. Divide internal extensions according to neighboring aligned profile lengths. Resolve remaining overlaps and short gaps using bit-score densities. Suppress the weight of a segment if at least half of it overlaps and less than half of the other segment overlaps. The smoothing window is the smaller of 60 and half the protein length. Merge contiguous pieces and repeat overlap reconciliation without further projection until the retained domains are disjoint.
7. Write the resolved domains in protein ID and coordinate order. Only the **first domain in coordinate order** classifies the protein for island detection. Later domains remain visible in the CSV. A protein without a qualifying domain has no arCOG classification.

`ArchProt.csv` has no header. The 14 fields are two empty fields, protein ID, protein length, protein span, aligned protein length, arCOG ID, an empty field, match code, score, E-value, profile length, profile span and a final empty field. Segments are written as `start-end` and joined with `=`.

## 5. Classify each locus

Apply the first matching rule in this table.

| Condition | Role | Effect |
|---|---|---|
| DefenseFinder calls the locus | Seed | Mark `+` even if its first arCOG is housekeeping |
| First arCOG belongs to the housekeeping list | Boundary | Stop the block and exclude the gene |
| First arCOG belongs to the defense list | Seed | Mark `+` |
| All other cases | Neighbor | Include only when the block contains a seed |

## 6. Delimit islands and write the table

Walk each contig in ascending gene order. Start a new block after each excluded boundary. Discard blocks without seeds. Multiple seeds in one block produce one island. Linear ends truncate blocks and those genes receive a partial flag in the annotation table. In circular mode start after a boundary and traverse one lap. A boundary-free circle with a seed contributes the whole contig as a single block and is flagged partial.

Write blocks in reverse traversal order and genes in descending order within each block, wrapping across the origin when necessary. Every row has eight tab-separated fields, including trailing empty fields.

| Column | Gene row | Closing row |
|---|---|---|
| 1 | `contig_order\|locus_tag` | `===` |
| 2 | `start..end` | Locus ID of the lowest-numbered seed |
| 3 | Strand | Number of genes in the preceding block |
| 4 | Assembly accession or empty | Same assembly |
| 5 | Nucleotide accession or contig ID | Same contig |
| 6 | Gene order | Empty |
| 7 | Native or generated protein ID | Empty |
| 8 | `+` for a seed, otherwise empty | Empty |

For example, boundaries at 3813 and 3802 enclose genes 3812 through 3803. Their count is 3812 − 3803 + 1 = 10. If genes 3808 and 3807 are both seeds the closing row names 3807. To compare two results, match by contig and included genes first. Then compare the seed flags and the closing locus separately.
