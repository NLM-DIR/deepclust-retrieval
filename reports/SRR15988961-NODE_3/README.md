# [SRR15988961](https://www.ncbi.nlm.nih.gov/sra/SRR15988961) · NODE_8 with and without the insertion

**Candidate mobile element.** A 7,463-bp insertion between genes D and E carries the **2,140-aa target** next to a **predicted 242-aa site-specific recombinase** (arCOG03164, HHsearch probability 100%, E = 1.4 × 10⁻³⁷). The reads support both arrangements locally. No single read spans both insertion junctions, and neither mobility nor the host is established.

**Origin unresolved.** The uninterrupted NODE_8 has no convincing placement on the [PR6 chromosome](https://www.ncbi.nlm.nih.gov/nuccore/CP084167.1). Fresh reads extend both ends. They support a longer genomic region, with no evidence that the 6,246-bp sequence closes into a circle.

### Extended NODE_8 without the insertion

[Joined FASTA](NODE_8_extended.fna) · [Six proteins](NODE_8_extended.faa) · [Annotations](NODE_8_extended.tsv) · [Interactive alignment · download HTML](NODE_3_read_map.html)

**7,163 bp** = 480 bp + the original 6,246 bp + 437 bp. The reverse complement of new NODE_2 and bases 7,785–11,532 of new NODE_1 share 77 bp (SPAdes edges 1701− and 1647−). The reconstruction preserves the two original bases that differ from the graph. No single read confirms the complete sequence.

| Gene | Joined coordinates | Original → joined aa | Annotation |
|---|---:|---:|---|
| A | 1–900 (-) | 140 → 300 | TauA-like ABC transporter binding protein · partial |
| B | 1,078–1,719 (+) | 213 → 213 | CopG/RHH DNA-binding family |
| C | 1,736–2,539 (+) | 267 → 267 | TauC family permease |
| D | 2,554–3,393 (+) | 279 → 279 | TauB family ATPase |
| E | 3,429–4,349 (+) | 306 → 306 | Glutaredoxin-like domain (aa 6–47) |
| F | 4,680–7,163 (+) | 682 → 828 | Unassigned · partial |

The two differences affect F. Joined positions 6,568 and 6,589 retain G and C (Gly630, Ala637). The graph has C and T (Ala630, Val637). A and F still lack stop codons.

**Why extension stopped.** One Illumina read reaches the new left boundary and three reach the right. All stop there. No retained short read supplies a base beyond either outward-facing terminal 77-mer. Neither end has a graph link. Nine Nanopore reads continue beyond the left edge and eight beyond the right. Their longest overhangs are 1,967 and 3,941 bases. Further extension needs a verified consensus.

### Original forms and insertion

![Aligned annotations of uninterrupted NODE_8 and the candidate insertion, with shared flanks A–F and inserted proteins T and R](NODE_8_genes.png)

[NODE_8 without insertion](NODE_8_uninterrupted.fna) · [Both contigs](NODE_8_arrangements.fna) · [Proteins](NODE_8_proteins.faa) · [Gene annotations](NODE_8_genes.tsv) · [HHsearch hits](NODE_8_hits.tsv) · [Junction reads](junction_support.tsv)

| Arrangement | Length | GeneMark predictions, left to right |
|---|---:|---|
| NODE_8, assembled by hybrid SPAdes | 6,246 bp | A B C D E F |
| NODE_8 with insertion, reconstructed | 13,709 bp | A B C D **T R** E F |

The six shared proteins are identical in both sequences. **T** matches the original target exactly (318/334 profile positions, E = 2.4 × 10⁻⁴¹). Neither arCOG nor CDD assigned it a function. **R** extends the earlier 110-aa prediction by 132 residues at its N-terminus. Its predicted start falls in the inferred bridge, so the full sequence is provisional.

### Where does NODE_8 belong?

The three strongest matches in [BLASTN K5NZBPCM014](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=K5NZBPCM014) were *Promethearchaeum syntrophicum* MK-D1, MK-D2 and MK-D3. Each matched **2,899 of 6,246 bp (46.4%)** across several loci. Three alignments in genes A–D map together on [MK-D1](https://www.ncbi.nlm.nih.gov/nuccore/CP042905.2) at 869,127–871,978 on the reverse strand. The downstream matches are elsewhere. No alignment among the 100 returned subjects extended past NODE_8 base 4,031. This supports a related gene cluster. It does not identify a host or a single chromosomal location.

The longest PR6 alignment at E ≤ 0.01 was 78 bp with 74.4% identity. Only gene D, an ATPase, had significant translated matches, scattered around PR6. No read extending past either end linked NODE_8 to PR6.

### What changed after recruiting against NODE_8

The first search targeted NODE_3 and missed the outer flanks. Its NODE_8 graph edge had no links. We screened both full runs against both forms, retained **487 Nanopore reads and 2,304 Illumina pairs**, then ran hybrid SPAdes again.

| Evidence | Left | Right |
|---|---:|---:|
| New short reads with extra bases beyond the old edge | 19 | 14 |
| Overhangs matching the new assembly exactly | 17 | 13 |
| Nanopore reads with extra bases | 16 | 5 |
| Additional sequence assembled | **480 bp** | **437 bp** |

SPAdes returned **two pieces**. New NODE_2 matches original positions 1–3,012 exactly on the reverse strand. New NODE_1 matches positions 2,936–6,246 with substitutions at 6,088 and 6,109. The pieces share 77 bp, and NODE_1 also contains insertion sequence. Neither piece alone establishes a longer uninterrupted molecule. On remapping, 20 long and 18 short reads aligned across each old boundary. Two long reads link the left extension to the uninterrupted site.

**End tests.** Neither end has an exact overlap with the other in either orientation. The only nonself BLASTN match among the 242 original contigs was 35 bp at positions 5,346–5,380. Across a simulated end-to-start junction, four Nanopore alignments reached just 4–12 bases onto the shorter side. No short read crossed it and no proper pair flanked it.

### Evidence for the insertion

The table and linked junction file describe the original NODE_3 recruitment. The fresh scan also found 10 primary Nanopore alignments across the uninterrupted site and 17 exact short reads.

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

For the second assembly, minimap2 2.26 (map-ont and sr) screened 11,139,186 Nanopore reads and 95,619,094 pairs. A hit by either mate retained the pair. We compared placements against the original 242 contigs plus the insertion candidate and circular PR6. We counted primary alignments at each outer edge with unaligned sequence beyond it. Hybrid SPAdes 4.3.0 used --only-assembler. We remapped to all 38 new contigs and tested circularity on midpoint-rotated NODE_8. The new and original assemblies have separate contig numbering.

GeneMarkS-T 5.1 predicted coding sequences on both strands in prokaryotic mode with genetic code 11. We searched eight distinct protein sequences with HHsearch 3.2.0 against arCOG (ar18.ar14), then CDD (250308) for sequences without a qualifying arCOG hit. Assignments require probability ≥95% and E ≤0.001. E has a glutaredoxin-like domain match at residues 6–47. Neither F nor T had a qualifying hit in either database. The FASTA and gene table include each shared protein once per arrangement.

The alignment shows one equivalent placement of the gap after NODE_8 base 2,936. Removing candidate bases 2,937–10,399 reproduces NODE_8 exactly. The boundaries below describe the source fragments, which share bases at the joins.

We compared NODE_3 with 242 hybrid SPAdes contigs using BLASTN on both strands (DUST on, E ≤ 0.01). NODE_8 bases 2,928–2,936 match NODE_3 bases 1–9 exactly. The reconstruction counts that overlap once. NODE_3 occupies 2,928–9,957 and the bridge occupies 9,958–10,398. The shared T at the right junction makes the precise breakpoint ambiguous.

The first 132 bridge bases follow the reverse strand of hybrid NODE_4, adjacent to an 83-bp exact match to the end of NODE_3. We extended through SRR15988961 reads 5204914/1, 42484827/1 and reverse-complemented 5204914/2 with exact overlaps of 25, 18 and 64 bp. The last read overlaps the right flank by 34 bp.

We remapped 308 [Nanopore reads](https://www.ncbi.nlm.nih.gov/sra/SRR15988950) and 318,758 Illumina pairs to all 242 hybrid contigs, including NODE_8, plus the candidate using minimap2 2.26 (map-ont and sr). These same reads informed reconstruction. The TSV counts primary alignments with aligned bases on both sides of each join. Left and uninterrupted reads must reach ≤2,927 and ≥2,937. Right reads must reach ≤10,398 and ≥10,402 to pass the three adjacent T bases. Bridge-start reads cross 9,957/9,958. A read can appear at two joins. Exact means a full read with zero edits or clipping. The original outer-end comparison counts each primary alignment once across the two arrangements. The original terminal reads are SRR15988961.46449318/2 (left) and SRR15988961.87544008/1 (right).

</details>

<details>
<summary>Earlier NODE_3 assembly · 7,030 bp</summary>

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
