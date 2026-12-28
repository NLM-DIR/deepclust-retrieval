# [SRR15988961](https://www.ncbi.nlm.nih.gov/sra/SRR15988961) · NODE_3 · 7,030 bp

> **No further extension or convincing link to the PR6 chromosome.** The closest hybrid SPAdes contig (6,733 bp) covers NODE_3 positions 50–6,781. Of 308 matching Nanopore reads, one split between an internal segment of NODE_3 and [PR6](https://www.ncbi.nlm.nih.gov/nuccore/CP084167.1). None of the 1,171 Illumina pairs that mapped to NODE_3 also mapped to PR6. The host remains unknown.

[Wu et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813620/) selected one 3.4-Mb contig from a 30-Mb metagenomic assembly to obtain the circular PR6 chromosome. Neither NODE_3 nor its predicted proteins matched PR6 at E ≤ 0.01.

[**Interactive read map and coverage graph**](NODE_3_read_map.html) · Select **Download raw file** on GitHub, then open the HTML in a browser.

[Joined contig](NODE_3.fna) · [Two proteins](NODE_3.faa) · [Annotations](island.tsv) · [HHsearch hits](arCOG_hits.tsv)

The 903-bp SAUTE fragment B matched the last 805 bp of the 6,932-bp SPAdes contig A exactly. Appending B’s final 98 bp preserved the target and extended the predicted upstream gene.

| GeneMark prediction | Coordinates (− strand) | Evidence |
|---|---:|---|
| Target · 2,140 aa | 198–6,620 | Unchanged. Matches 318/334 positions of the five-protein profile (95.2%, E = 2.4 × 10⁻⁴¹). Function unknown. |
| Upstream neighbor · 110 aa | 6,662–6,994 | Residues 1–67 match arCOG03164, site-specific integrase–resolvase family (99.3%, E = 2 × 10⁻¹⁶). |

The original SPAdes and SAUTE assemblies used SRR15988961. GeneMarkS-T 5.1 (code 11) found only one neighbor.

### Why the extension stops here

Illumina reads cover every coding base. Nanopore reads from [SRR15988950](https://www.ncbi.nlm.nih.gov/sra/SRR15988950) cover 6,422 of 6,423 coding bases together, but none spans the gene. Median Nanopore depth jumps from 6× in the gene to 171× immediately beyond it. Several longer hybrid contigs match only the right end, leaving the flanking sequence ambiguous. No convincing read or pair closes NODE_3 into a circle.

The hybrid protein differs only at the last residue (G2140R). At base 203, Illumina favors the original C over T by 89 to 17 and Nanopore by 77 to 2. The original sequence is retained.

![Exact overlap and predicted genes on the joined contig](island.png)
