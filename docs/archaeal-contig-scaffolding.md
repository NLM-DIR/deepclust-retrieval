# Can related archaeal drafts resolve each other's contig order?

Each draft gets its own scaffold layout. To join two contigs, at least one original contig from another assembly must align across both facing ends. The output identifies the original contig and the aligned intervals, so a reader can inspect the evidence for an individual join.

## From alignments to scaffolds

1. **Treat each draft as a target.** Align its input contigs against each of the other assemblies in the chosen set with minimap2. Keep the direction of the alignment because the mapping quality and primary alignment assignment are query-specific. A chromosome can serve as a witness just as a draft contig can.
2. **Locate the facing ends.** On one original reference contig, look for consecutive alignments to two different target contigs. Use the strand to identify the two ends that face each other. Project any unaligned terminal bases onto the interval between them. In the current RefSeq benchmark, each primary alignment must cover at least 1,000 query bases at ≥90% identity and MAPQ ≥30. Identity is the number of matching bases divided by the alignment block length in minimap2’s PAF output. Each facing end may overhang by at most 200 bp. The projected gap must be 0–2,000 bp. A reference N within the spanning interval disqualifies this observation.
3. **Choose which joins to consider.** The minimap2 backend proposes all qualifying bridges. The ntJoin backend uses a minimizer graph to propose an order with contig cutting disabled. It submits the resulting full-contig adjacencies to the same minimap2 evidence and contradiction checks. Qualified alternative placements can block a join even if ntJoin did not propose the alternative. [minimap2](https://github.com/lh3/minimap2) · [ntJoin](https://github.com/BirolLab/ntJoin)
4. **Count distinct supporting assemblies.** A reference assembly contributes at most one vote to a given oriented join. Every qualifying source contig and alignment interval remains in the evidence table. The original three-draft fixture used a minimum of one. The taxonomy-aware run requires two distinct witness assemblies. Two assembly accessions can belong to closely related isolates or even the same biological material.
5. **Write a separate layout for each target.** Accepted end-to-end joins form linear paths. The output preserves each original target contig once, reverse-complements it where appropriate, and inserts 100 Ns to represent an unknown gap. The scaffold FASTA and AGP carry the order and orientation. The 100 Ns are a convention. The reference-derived estimate is reported separately. [AGP specification](https://www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/)

## What happens when the evidence disagrees?

| What the original contigs show | Decision at the affected end |
| --- | --- |
| One witness bridges A-right to B-left. Another bridges A-right to C-left. | At the same eligible tier, both alternatives stay open even if one has more witnesses. Other ends can still be scaffolded. |
| Two witnesses disagree on which end of B faces A. | The orientations compete for the same end of A. Both are withheld. |
| A reference ends inside A or has an N-gap across the proposed join. | It contributes no vote. Missing coverage alone cannot contradict a join. |
| An aligned region has competing eligible placements or its placements overlap on the reference. | Ambiguous placements cannot anchor the join. |
| Accepted edges would close a cycle. | The cycle remains unresolved. The program does not choose a break or infer circularity. |

For example, draft A in the three-draft fixture joins the right ends of A1 and A2. B1 supports this placement with two alignments meeting at reference offset 24,000. A second contig, C2, supports the same adjacency in the opposite reference orientation. Both projected gaps are zero. In a separate test, one witness was constructed with a rearrangement. Both incompatible joins were reported with the names of the original contigs, and neither was accepted.

For each target, `joins.tsv` gives the oriented ends, vote count, decision and competing join IDs. `evidence.tsv` connects each ID to the source assembly, source contig, strands, alignment coordinates, mapping quality, identity and estimated gap. Coordinates in this table are zero-based, half-open.

## Evidence so far

The first known-answer test used three different fragmentations of an 84,000-bp interval of the *Haloferax volcanii* DS2 chromosome. Some pieces were reversed. The intact interval was withheld. Both backends recovered all seven expected oriented joins with two named witnesses each. Both also passed separate tests with a competing rearrangement, a gap in a witness and two identical repeat copies. This establishes behavior on known cuts in one genome. It does not measure accuracy between strains. [RefSeq chromosome NC_013967.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_013967.1)

### Held-out RefSeq chromosome

The farm test used the 2,014,239-bp chromosome of *Halobacterium salinarum* NRC-1 (NC_002607.1). We cut it every 100,000 bases into 21 pieces, shuffled the records and reversed a subset. Only the pieces entered the alignment. The scoring step used the withheld native order and orientation, counting the 20 internal boundaries. All five original R1 replicons and all three 91-R6 replicons were available as witnesses. The test excludes the circular origin adjacency. [NRC-1 RefSeq assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000006805.1/) · [R1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000069025.1/) · [91-R6](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_004799605.1/)

The original 98% identity cutoff came from the near-identical draft fixture. It had not been calibrated on these strains. We repeated the benchmark at 90%, changing only the minimum alignment identity. Both runs used the same minimap2 `asm5` alignment settings and required two distinct witness assemblies.

| Minimum identity | Backend | Native joins proposed | Correct joins accepted | Incorrect joins accepted | Native joins unresolved | Output scaffolds |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 98% | minimap2 | 12 of 20 | 6 | 0 | 14 | 15 |
| 98% | ntJoin with minimap2 evidence | 20 of 20 | 6 | 0 | 14 | 15 |
| 90% | minimap2 | 18 of 20 | 14 | 0 | 6 | 7 |
| 90% | ntJoin with minimap2 evidence | 20 of 20 | 14 | 0 | 6 | 7 |

At 90%, both methods retained the six previously accepted joins and recovered eight more, after bases **900,000, 1,100,000, 1,200,000, 1,400,000, 1,700,000, 1,800,000, 1,900,000 and 2,000,000**. Of the remaining boundaries, 300 kb had only 91-R6 support. The 700-, 800- and 1,300-kb cuts had only R1 support. Neither witness supplied a qualifying bridge at 100 or 200 kb. Both output FASTAs agreed with their AGPs and retained all 21 pieces exactly once.

![NRC-1 pieces aligned to the R1 and 91-R6 chromosomes, with detailed alignments across the 500-kb and 900-kb cuts](../figures/archaeal-refseq-contig-alignment.png)

At 500 kb both witnesses pass at either threshold. At 900 kb the 91-R6 flanks have 95.35% and 91.39% identity. Both clear 90%, and R1 and 91-R6 each project a zero-base gap between the facing ends. The overview shows chromosomal alignments after placing the shuffled NRC-1 pieces back in their known positions for display. The scaffolder never saw that order.

These are controlled breaks in one complete chromosome. Actual draft breaks are often harder to place. R1 and NRC-1 are closely related laboratory strains. Fourteen correct joins on one held-out chromosome do not establish an optimal identity cutoff across the archaeal collection. [Comparison of the strains](https://pubmed.ncbi.nlm.nih.gov/31797576/)

## How taxonomic distance changes a decision

The joint workflow takes a lineage table with species, genus and family for every assembly. It considers the two ends of each candidate join. Different ends of the same contig can resolve at different ranks.

| Available evidence at an open end | Action |
| --- | --- |
| Two distinct same-species witnesses support one unambiguous join. | Accept at species rank. Record any broader-rank alternative for inspection. |
| Same-species witnesses support incompatible neighbors or orientations. | Lock the disputed end as unresolved. Broader-rank evidence cannot break the tie. |
| Same-species evidence is insufficient. | Add witnesses from other species in the genus. Keep the narrower evidence and require two distinct witnesses in total. A conflict at this stage locks the disputed end. |
| Evidence through genus is still insufficient. | Add other genera in the family under the same rules. Leave the end open if the evidence remains insufficient or contradictory. |

A join requires a direct bridge in the target comparison. The program can pool additional original witnesses through another draft when the two proposed joins project to **the same left and right coordinates on the same original contig in the same assembly**. It checks both coordinates, keeps the donor join and witness identifiers, and excludes the target itself from the vote. The shared contig counts once. A conflicting donor cannot transfer support at the disputed tier. No inferred scaffold supplies evidence. The pool report and contig-ID table allow a reader to trace the original observations.

The RefSeq test only exercised the species tier and produced no pooled votes. Separate decision-rule checks exercised genus and family fallback, wider-rank disagreement after species acceptance, same-species contradictions, and a shared breakpoint where shifting one coordinate by one base prevented pooling. They test the rules, not cross-genus biological accuracy.

## Running on a collection

The joint implementation has three stages. `init` records the manifest, taxonomy, executable paths, thresholds, number of tasks, and the count of within-family comparison pairs. The farm `worker` assigns complete targets to array tasks and writes one compressed evidence file per task. It aligns each target to the other available assemblies in its family. The `reduce` stage applies the taxonomic rules to the observations and writes a single archive with the scaffold FASTA, AGP, join decisions and witness tables for each genome. Each target retains its own layout. Current workers collect all eligible family evidence, even where the decision ultimately resolves at species rank.

With exactly 9,000 genomes, an unrestricted all-pairs search would involve 40,495,500 distinct pairs, or up to 80,991,000 directional alignments. Grouping by family gives an upper bound of **the sum of n × (n − 1) over families**, where n is the assembly count in each family. A family containing thousands of genomes can still dominate the work. The 9,000-genome manifest is pending. Production alignment count, storage and runtime have not been measured.
