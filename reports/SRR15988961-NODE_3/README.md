# [SRR15988961](https://www.ncbi.nlm.nih.gov/sra/SRR15988961) · NODE_3 · 7,030 bp

> **NODE_3’s host remains unknown.** [Wu et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813620/) selected one 3.4-Mb contig from a 30-Mb metagenomic assembly and circularized it to obtain the [PR6 chromosome](https://www.ncbi.nlm.nih.gov/nuccore/CP084167.1). Neither NODE_3 nor its two predicted proteins matched that chromosome at E ≤ 0.01.

[Joined contig](NODE_3.fna) · [Two proteins](NODE_3.faa) · [Annotations](island.tsv) · [HHsearch hits](arCOG_hits.tsv)

The 903-bp SAUTE fragment B matched the last 805 bp of the 6,932-bp SPAdes contig A exactly. Appending B’s final 98 bp preserved the target and extended the predicted upstream gene.

| GeneMark prediction | Coordinates (− strand) | Evidence |
|---|---:|---|
| Target · 2,140 aa | 198–6,620 | Unchanged. Matches 318/334 positions of the five-protein profile (95.2%, E = 2.4 × 10⁻⁴¹). Function unknown. |
| Upstream neighbor · 110 aa | 6,662–6,994 | Residues 1–67 match arCOG03164, site-specific integrase–resolvase family (99.3%, E = 2 × 10⁻¹⁶). |

Both assemblies used reads from the same run. The join rests on sequence overlap. GeneMarkS-T 5.1 (code 11) recovered one neighbor. The ±5-gene region remains incomplete.

![Exact overlap and predicted genes on the joined contig](island.png)
