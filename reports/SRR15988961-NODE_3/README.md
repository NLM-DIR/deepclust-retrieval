# [SRR15988961](https://www.ncbi.nlm.nih.gov/sra/SRR15988961) · NODE_8 with and without the insertion

**Candidate mobile element.** A 7,463-bp insertion between genes D and E carries the **2,140-aa target** next to a **predicted 242-aa site-specific recombinase** (arCOG03164, HHsearch probability 100%, E = 1.4 × 10⁻³⁷). The reads support both arrangements locally. No single read spans both insertion junctions, and neither mobility nor the host is established.

![Aligned annotations of uninterrupted NODE_8 and the candidate insertion, with shared flanks A–F and inserted proteins T and R](NODE_8_genes.png)

[Both contigs](NODE_8_arrangements.fna) · [Proteins](NODE_8_proteins.faa) · [Gene annotations](NODE_8_genes.tsv) · [HHsearch hits](NODE_8_hits.tsv) · [Junction reads](junction_support.tsv) · [Earlier NODE_3 coverage map](NODE_3_read_map.html)

| Arrangement | Length | GeneMark predictions, left to right |
|---|---:|---|
| NODE_8, assembled by hybrid SPAdes | 6,246 bp | A B C D E F |
| NODE_8 with insertion, reconstructed | 13,709 bp | A B C D **T R** E F |

The six shared proteins are identical in both sequences. **T** matches the original target exactly (318/334 profile positions, E = 2.4 × 10⁻⁴¹). Neither arCOG nor CDD assigned it a function. **R** extends the earlier 110-aa prediction by 132 residues at its N-terminus. Its predicted start falls in the inferred bridge, so the full sequence is provisional.

### Why NODE_8 stops here

Both arrangements have the same outer ends. NODE_8 is a single SPAdes graph edge (200355) with **no links at either end**. The two outer genes, A and F, both run off the contig without a stop codon.

| Evidence in the retained reads | Left end | Right end |
|---|---:|---:|
| Closest primary Nanopore alignment stops short by | 326 bp | 467 bp |
| Illumina reads reaching the terminal base | 1 | 1 |
| Bases extending past the end in those reads | 0 | 0 |

Both 150-bp reads align end to end and their mates fall inside NODE_8. **No retained read bridges either end.** Recruitment targeted NODE_3 and its matching long reads, so reads outside NODE_8 could have been missed. Testing that possibility requires recruiting against the two outer ends from the full runs.

### Evidence for the insertion

| Junction | Nanopore reads reaching the NODE_3 interior | Exact Illumina reads |
|---|---:|---:|
| Left flank → NODE_3 | 4 | 3 |
| Bridge → right flank | 8 | 6 |
| Uninterrupted NODE_8 | — | 17 |

The 12 long reads counted here extend past the repeated ends into NODE_3 positions 305–6,435. All 12 have MAPQ 60 in the competitive alignment. The uninterrupted sequence has 17 exact reads from 15 pairs. Counts use retained reads and cannot estimate the frequency of either arrangement.

**Why NODE_3 was hard to place.** Four other hybrid contigs match the left end through base 304. On the right, 20 other contigs match some part of bases 6,436–7,030. Many reads that appeared clipped on NODE_3 alone align farther on other copies. The hybrid assembly's closest contig, NODE_7 (6,733 bp), covers NODE_3 bases 50–6,781.

**Sequence uncertainty.** Exact Illumina reads collectively cover all 441 bridge bases. At bridge positions 311, 340, 376, 423 and 439 the most common Illumina base differs from the reconstruction. The eight long reads spanning the bridge from the interior favor the reported bases. A six-T run at 424–429 has uncertain length. The original NODE_3 sequence is unchanged. Hybrid NODE_7 predicts G2140R, so the protein’s last residue remains uncertain.

<details>
<summary>Annotation, reconstruction and read counting</summary>

GeneMarkS-T 5.1 predicted coding sequences on both strands in prokaryotic mode with genetic code 11. We searched eight distinct protein sequences with HHsearch 3.2.0 against arCOG (ar18.ar14), then CDD (250308) for sequences without a qualifying arCOG hit. Assignments require probability ≥95% and E ≤0.001. E has a glutaredoxin-like domain match at residues 6–47. Neither F nor T had a qualifying hit in either database. The FASTA and gene table include each shared protein once per arrangement.

The alignment shows one equivalent placement of the gap after NODE_8 base 2,936. Removing candidate bases 2,937–10,399 reproduces NODE_8 exactly. The boundaries below describe the source fragments, which share bases at the joins.

We compared NODE_3 with 242 hybrid SPAdes contigs using BLASTN on both strands (DUST on, E ≤ 0.01). NODE_8 bases 2,928–2,936 match NODE_3 bases 1–9 exactly. The reconstruction counts that overlap once. NODE_3 occupies 2,928–9,957 and the bridge occupies 9,958–10,398. The shared T at the right junction makes the precise breakpoint ambiguous.

The first 132 bridge bases follow the reverse strand of hybrid NODE_4, adjacent to an 83-bp exact match to the end of NODE_3. We extended through SRR15988961 reads 5204914/1, 42484827/1 and reverse-complemented 5204914/2 with exact overlaps of 25, 18 and 64 bp. The last read overlaps the right flank by 34 bp.

We remapped 308 [Nanopore reads](https://www.ncbi.nlm.nih.gov/sra/SRR15988950) and 318,758 Illumina pairs to all 242 hybrid contigs, including NODE_8, plus the candidate using minimap2 2.26 (map-ont and sr). These same reads informed reconstruction. The TSV counts primary alignments with aligned bases on both sides of each join. Left and uninterrupted reads must reach ≤2,927 and ≥2,937. Right reads must reach ≤10,398 and ≥10,402 to pass the three adjacent T bases. Bridge-start reads cross 9,957/9,958. A read can appear at two joins. Exact means a full read with zero edits or clipping. The outer-end comparison counts each primary alignment once across the two arrangements. The terminal reads are SRR15988961.46449318/2 (left) and SRR15988961.87544008/1 (right).

</details>

<details>
<summary>Earlier NODE_3 assembly · 7,030 bp</summary>

[Original coverage map · download HTML and open locally](NODE_3_read_map.html)

[Wu et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813620/) selected the [PR6 chromosome](https://www.ncbi.nlm.nih.gov/nuccore/CP084167.1) from a mixed assembly. One long read split between PR6 and an internal NODE_3 segment. None of the 1,171 Illumina pairs mapped to NODE_3 also mapped to PR6. This does not establish chromosome membership.

[Joined contig](NODE_3.fna) · [Two proteins](NODE_3.faa) · [Annotations](island.tsv) · [HHsearch hits](arCOG_hits.tsv)

The 903-bp SAUTE fragment B matched the last 805 bp of the 6,932-bp SPAdes contig A exactly. Appending B’s final 98 bp preserved the target and extended the predicted upstream gene.

| GeneMark prediction | Coordinates (− strand) | Evidence |
|---|---:|---|
| Target · 2,140 aa | 198–6,620 | Unchanged. Matches 318/334 positions of the five-protein profile (95.2%, E = 2.4 × 10⁻⁴¹). Function unknown. |
| Upstream neighbor · 110 aa | 6,662–6,994 | Residues 1–67 match arCOG03164, site-specific integrase–resolvase family (99.3%, E = 2 × 10⁻¹⁶). |

The original SPAdes and SAUTE assemblies used SRR15988961. GeneMarkS-T 5.1 (code 11) found only one neighbor.

![Exact overlap and predicted genes on the joined contig](island.png)

</details>
