# Can related archaeal drafts resolve each other's contig order?

Each draft gets its own scaffold layout. To join two contigs, at least one original contig from another assembly must align across both facing ends. The output identifies the original contig and the aligned intervals, so a reader can inspect the evidence for an individual join.

## From alignments to scaffolds

1. **Treat each draft as a target.** Align its input contigs against each of the other assemblies in the chosen set with minimap2. Keep the direction of the alignment because the mapping quality and primary alignment assignment are query-specific. A chromosome can serve as a witness just as a draft contig can.
2. **Locate the facing ends.** On one original reference contig, look for consecutive alignments to two different target contigs. Use the strand to identify the two ends that face each other. Project any unaligned terminal bases onto the interval between them. In the example settings, each alignment must cover at least 1,000 query bases at ≥98% identity and primary MAPQ ≥30. Each facing end may overhang by at most 200 bp. The projected gap must be 0–2,000 bp. A reference N within the spanning interval disqualifies this observation.
3. **Choose which joins to consider.** The minimap2 backend proposes all qualifying bridges. The ntJoin backend uses a minimizer graph to propose an order with contig cutting disabled. It submits the resulting full-contig adjacencies to the same minimap2 evidence and contradiction checks. Qualified alternative placements can block a join even if ntJoin did not propose the alternative. [minimap2](https://github.com/lh3/minimap2) · [ntJoin](https://github.com/BirolLab/ntJoin)
4. **Count distinct supporting assemblies.** A reference assembly contributes at most one vote to a given oriented join. Every qualifying source contig and alignment interval remains in the evidence table. The configurable minimum support in the example is one assembly. Two assembly accessions can belong to closely related isolates or even the same biological material.
5. **Write a separate layout for each target.** Accepted end-to-end joins form linear paths. The output preserves each original target contig once, reverse-complements it where appropriate, and inserts 100 Ns to represent an unknown gap. The scaffold FASTA and AGP carry the order and orientation. The 100 Ns are a convention. The reference-derived estimate is reported separately. [AGP specification](https://www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/)

## What happens when the evidence disagrees?

| What the original contigs show | Decision at the affected end |
| --- | --- |
| One witness bridges A-right to B-left. Another bridges A-right to C-left. | Both alternatives stay open, even if one has more witnesses. Other ends of these contigs can still be scaffolded. |
| Two witnesses disagree on which end of B faces A. | The orientations compete for the same end of A. Both are withheld. |
| A reference ends inside A or has an N-gap across the proposed join. | It contributes no vote. Missing coverage alone cannot contradict a join. |
| An aligned region has competing eligible placements or its placements overlap on the reference. | Ambiguous placements cannot anchor the join. |
| Accepted edges would close a cycle. | The cycle remains unresolved. The program does not choose a break or infer circularity. |

For example, draft A in the three-draft fixture joins the right ends of A1 and A2. B1 supports this placement with two alignments meeting at reference offset 24,000. A second contig, C2, supports the same adjacency in the opposite reference orientation. Both projected gaps are zero. In a separate test, one witness was constructed with a rearrangement. Both incompatible joins were reported with the names of the original contigs, and neither was accepted.

For each target, `joins.tsv` gives the oriented ends, vote count, decision and competing join IDs. `evidence.tsv` connects each ID to the source assembly, source contig, strands, alignment coordinates, mapping quality, identity and estimated gap. Coordinates in this table are zero-based, half-open.

## Evidence so far

The first known-answer test used three different fragmentations of an 84,000-bp interval of the *Haloferax volcanii* DS2 chromosome. Some pieces were reversed. The intact interval was withheld. Both backends recovered all seven expected oriented joins with two named witnesses each. Both also passed separate tests with a competing rearrangement, a gap in a witness and two identical repeat copies. This establishes behavior on known cuts in one genome. It does not measure accuracy between strains. [RefSeq chromosome NC_013967.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_013967.1)

The next test uses three complete *Halobacterium salinarum* RefSeq assemblies. The NRC-1 chromosome will be split and its true order withheld. R1 and 91-R6 will supply the witnesses. The outcome will count correct oriented joins, incorrect accepted joins and unresolved native boundaries. NRC-1 and R1 are closely related laboratory strains, which matters when interpreting agreement. [NRC-1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000006805.1/) · [R1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000069025.1/) · [91-R6](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_004799605.1/) · [Comparison of the three strains](https://pubmed.ncbi.nlm.nih.gov/31797576/)

## Joint evidence and the 9,000-genome collection

The current baseline scaffolds each target in turn using original contigs from the other drafts. The agreed joint extension pools observations when two proposed joins map to the exact same breakpoint interval on the same original reference contig. Each target still needs its own direct spanning witness. Local contradictions still veto a join. Scaffolds inferred in one draft must never become independent votes in another.

With exactly 9,000 genomes there are 40,495,500 distinct non-self pairs, or up to 80,991,000 directional alignments under the baseline algorithm. The farm can distribute the alignments. The collection manifest, choice of comparison pairs and performance on the full collection are still open. The small tests do not establish throughput or biological accuracy at this scale.
