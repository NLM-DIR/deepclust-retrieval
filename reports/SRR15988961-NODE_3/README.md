# [SRR15988961](https://www.ncbi.nlm.nih.gov/sra/SRR15988961) · NODE_8 with and without NODE_3

**The reads support NODE_8 with and without a 7,463-bp insertion.** The 13,709-bp candidate places the original NODE_3 and a 441-bp bridge between NODE_8 flanks. No single read spans both junctions. The host and mobility of the sequence remain unresolved.

[Both arrangements · FASTA](NODE_8_arrangements.fna) · [Junction reads · TSV](junction_support.tsv) · [Original coverage map · HTML](NODE_3_read_map.html)

```text
 6,246 bp   NODE_8 ────────────┬───────────────────────────────── NODE_8
13,709 bp   NODE_8 1–2,927 ────┴── NODE_3 7,030 ── 441 ── NODE_8 2,936–6,246
```

| Junction | Nanopore reads reaching the NODE_3 interior | Exact Illumina reads |
|---|---:|---:|
| Left flank → NODE_3 | 4 | 3 |
| Bridge → right flank | 8 | 6 |
| Uninterrupted NODE_8 | — | 17 |

The 12 long reads counted here extend past the repeated ends into NODE_3 positions 305–6,435. All 12 have MAPQ 60 in the competitive alignment. The uninterrupted sequence has 17 exact reads from 15 pairs. The earlier 24 exact matches crossed position 2,936 before adding the candidate and requiring reads to span the shared nine bases. Counts use retained reads and cannot estimate how frequent either arrangement is.

**Why assembly stalled.** Four other hybrid contigs match the left end through base 304. On the right, 20 other contigs match some part of bases 6,436–7,030. Many reads that appeared clipped on NODE_3 alone align farther on other copies. The hybrid assembly's closest contig, NODE_7 (6,733 bp), covers NODE_3 bases 50–6,781.

**Sequence uncertainty.** Exact Illumina reads collectively cover all 441 bridge bases. At bridge positions 311, 340, 376, 423 and 439 the most common Illumina base differs from the reconstruction. The eight long reads spanning the bridge from the interior favor the reported bases. A six-T run at 424–429 has uncertain length. The original NODE_3 sequence is unchanged. Hybrid NODE_7 predicts G2140R, so the protein’s last residue remains uncertain.

<details>
<summary>Reconstruction and counting rules</summary>

We compared NODE_3 with 242 hybrid SPAdes contigs using BLASTN on both strands (DUST on, E ≤ 0.01). NODE_8 bases 2,928–2,936 match NODE_3 bases 1–9 exactly. The reconstruction counts that overlap once. NODE_3 occupies 2,928–9,957 and the bridge occupies 9,958–10,398. The shared T at the right junction makes the precise breakpoint ambiguous.

The first 132 bridge bases follow the reverse strand of hybrid NODE_4, adjacent to an 83-bp exact match to the end of NODE_3. We extended through SRR15988961 reads 5204914/1, 42484827/1 and reverse-complemented 5204914/2 with exact overlaps of 25, 18 and 64 bp. The last read overlaps the right flank by 34 bp.

We remapped 308 [Nanopore reads](https://www.ncbi.nlm.nih.gov/sra/SRR15988950) and 318,758 Illumina pairs to all 242 hybrid contigs, including NODE_8, plus the candidate using minimap2 2.26 (map-ont and sr). These same reads informed reconstruction. The TSV counts primary alignments with aligned bases on both sides of each join. Left and uninterrupted reads must reach ≤2,927 and ≥2,937. Right reads must reach ≤10,398 and ≥10,402 to pass the three adjacent T bases. Bridge-start reads cross 9,957/9,958. A read can appear at two joins. Exact means a full read with zero edits or clipping. The linked HTML shows the earlier NODE_3-only map. Download it and open it in a browser.

</details>

### Original NODE_3 · 7,030 bp

[Wu et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813620/) selected the [PR6 chromosome](https://www.ncbi.nlm.nih.gov/nuccore/CP084167.1) from a mixed assembly. One long read split between PR6 and an internal NODE_3 segment. None of the 1,171 Illumina pairs mapped to NODE_3 also mapped to PR6. This does not establish chromosome membership.

[Joined contig](NODE_3.fna) · [Two proteins](NODE_3.faa) · [Annotations](island.tsv) · [HHsearch hits](arCOG_hits.tsv)

The 903-bp SAUTE fragment B matched the last 805 bp of the 6,932-bp SPAdes contig A exactly. Appending B’s final 98 bp preserved the target and extended the predicted upstream gene.

| GeneMark prediction | Coordinates (− strand) | Evidence |
|---|---:|---|
| Target · 2,140 aa | 198–6,620 | Unchanged. Matches 318/334 positions of the five-protein profile (95.2%, E = 2.4 × 10⁻⁴¹). Function unknown. |
| Upstream neighbor · 110 aa | 6,662–6,994 | Residues 1–67 match arCOG03164, site-specific integrase–resolvase family (99.3%, E = 2 × 10⁻¹⁶). |

The original SPAdes and SAUTE assemblies used SRR15988961. GeneMarkS-T 5.1 (code 11) found only one neighbor.

![Exact overlap and predicted genes on the joined contig](island.png)
