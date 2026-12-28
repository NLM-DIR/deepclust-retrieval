# SRR15988961 · NODE_3 and its possible extension

**The 2,140 aa protein is intact on the 6,932 bp SPAdes contig.** A short SAUTE fragment supports 98 more bases upstream of the gene. The longer SAUTE path shares an imperfect overlap with this fragment, so the evidence does not establish a continuous region with five genes on each side.

[Three nucleotide sequences](NODE_3.fna) · [All 12 protein predictions](NODE_3.faa) · [Gene coordinates and annotations](island.tsv) · [HHsearch hits](arCOG_hits.tsv) · [Full-size graph](island.png)

![Relative orientation of the three records, ten mismatch positions and GeneMark calls](island.png)

## Which sequences belong together?

| Record | Source and length | Evidence |
|---|---|---|
| **A** | SPAdes NODE_3 · 6,932 bp | A1 spans 198–6,620 on the minus strand. Only 312 bp remain upstream and 197 bp downstream. |
| **B** | SAUTE path `7:1:40791` · 903 bp | B 1–805 matches A 6,128–6,932 exactly. B 806–903 adds 98 candidate bases at the right edge of A. |
| **C** | SAUTE path `2:1:269043` · 8,349 bp | B 704–903 matches C 8,349–8,150 in reverse orientation at 190 of 200 bases (95%). C lacks the intact target. |

The nucleotide FASTA keeps the original headers and orientations. The number `6932` in both SAUTE headers identifies their input target. The actual path lengths are 903 and 8,349 bp. All coordinates are 1-based and inclusive.

### Why the longer extension is uncertain

- **The differences occur on both sides of the SPAdes boundary.** C disagrees at 5 of the 102 bases already present in A and at 5 of the 98 new bases in B. The longest uninterrupted exact match between B and reverse-complemented C is 38 bp.
- **The overlap is in the neighboring gene.** B1 reproduces residues 1–164 of A1. A2 matches residues 46–122 of B2 exactly, but GeneMark gives them different starts. B2 residues 1–66 and C8 residues 78–143 agree at 63 of 66 positions. The three amino acid differences are I/N, L/H and Y/C (B2/C8).
- **A related segment occurs elsewhere on C.** B2 and C8 both match arCOG03164, a site-specific integrase–resolvase family, over 79 and 119 alignment columns respectively. C3, roughly 5 kb away from C8, has a weaker 25-column hit to the same family. This makes it harder to place the overlap uniquely. Related gene copies, strain variation or sequence errors could account for the differences. These matches alone cannot distinguish them.
- **The graph provides no bridge.** B and C are separate segments without incident links in the final SAUTE graph. No check of read pairs spanning the proposed junction was performed here. Both assemblies draw on the same Illumina run.

Adding B's 98 bases to A would give **7,030 bp**. Placing C after that with a 200 bp overlap would give a **hypothetical 15,179 bp** span and require choices at ten conflicting bases. Neither join is included in the FASTA. The genes on C cannot be counted as confirmed neighbors of A1.

<details>
<summary>Inspect the 200 bp overlap in the orientation of B</summary>

`|` marks a match and `.` marks a difference. C is reverse-complemented. Coordinates refer to the original records.

```text
B     704  GCAATCAGTGCCATCAAATCCGTCACCAGCTGCTCCTCCAAAGAAGTGTT  753
           ||||||||.|||||||||||||||||||||||.|||||||||||||||||
C RC 8349  GCAATCAGCGCCATCAAATCCGTCACCAGCTGTTCCTCCAAAGAAGTGTT  8300

B     754  CAATCCACGCTCCACCTCGATTATCGGCACATCATAAATCCCGCAAACAT  803
           |||||||||||||||||||||.|||||||||||..|||||||||||||||
C RC 8299  CAATCCACGCTCCACCTCGATAATCGGCACATCGCAAATCCCGCAAACAT  8250

B     804  ATTCCAGAAATGGAAACCCGAATCTTGTGAGCCGATCCTTGTAAGCAATC  853
           ||||.||||||||||||||||||||||||.||||||||||.||.||||||
C RC 8249  ATTCGAGAAATGGAAACCCGAATCTTGTGTGCCGATCCTTATAGGCAATC  8200

B     854  AGCACCCGTGCCACCTTCCTCTGCTCAATTTGCTTCAGCAGCCGCCACAA  903
           |||||||||||||||||||||||||||.||||||||||||||||||||||
C RC 8199  AGCACCCGTGCCACCTTCCTCTGCTCATTTTGCTTCAGCAGCCGCCACAA  8150
```

</details>

## Protein predictions

A1 is `NODE_3_length_6932_cov_4.695259_1`. GeneMark reproduced the original Prodigal sequence exactly. The earlier five-protein profile matched **318 of 334 positions (95.2%)** at A1 residues 1,575–1,956 (HHsearch probability 100%, E = 2.4 × 10⁻⁴¹). This is separate from the functional annotation below.

| ID | Record coordinates | Strand | aa | Best qualifying profile hit | Query span (aa) | Probability | E-value |
|---|---:|:---:|---:|---|---:|---:|---:|
| **A1** | 198–6,620 | - | 2,140 | Unassigned | — | — | — |
| **A2** | 6,662–6,895 | - | 77 | arCOG03164 · Site-specific integrase-resolvase | 8–34 | 95.1% | 0.00044 |
| **B1** † | 2–493 | - | 164 | Unassigned | — | — | — |
| **B2** † | 535–903 | - | 122 | arCOG03164 · Site-specific integrase-resolvase | 1–79 | 99.5% | 2.2E-18 |
| **C1** † | 3–2,183 | - | 727 | Unassigned | — | — | — |
| **C2** | 2,304–2,489 | + | 61 | Unassigned | — | — | — |
| **C3** | 2,486–2,719 | - | 77 | arCOG03164 · Site-specific integrase-resolvase | 32–56 | 95.0% | 0.00047 |
| **C4** | 2,753–3,463 | - | 236 | arCOG00362 · Signal recognition particle receptor subunit beta, a GTPase | 38–217 | 99.7% | 4.2E-23 |
| **C5** | 3,686–4,642 | + | 318 | arCOG00196 · ABC-type multidrug transport system, ATPase component | 4–315 | 100.0% | 2.2E-85 |
| **C6** | 4,692–5,987 | + | 431 | arCOG01463 · ABC-type multidrug transport system, permease component | 235–426 | 99.6% | 1E-20 |
| **C7** | 6,370–7,734 | + | 454 | Unassigned | — | — | — |
| **C8** † | 7,919–8,347 | + | 143 | arCOG03164 · Site-specific integrase-resolvase | 21–143 | 99.6% | 9.5E-21 |

† B1, C1 and C8 reach a sequence edge without a stop codon. B2 starts at an edge, so its start is uncertain. Gene arrows use the native FASTA coordinates.

Seven predictions have qualifying arCOG hits. The other five, including A1, had no qualifying CDD match. The 12 calls include overlapping fragments. Counts refer to predictions on separate records. An unassigned protein has no hit passing both thresholds. A local match supports a domain assignment, and its function may cover only part of the protein.

## How the records were generated

1. The original search used five full protein queries (WP_147661429.1, RLI63054.1, MHA1613029.1, MCF2141045.1 and MHA1747002.1) against LOGAN v1.2 contigs for [SRR15988961](https://www.ncbi.nlm.nih.gov/sra/SRR15988961) with TBLASTN (SEG on, E < 1). Minimap2 in short-read mode recruited 5,197 pairs through 50 matching contigs. SPAdes 4.3.0 assembled those pairs with `--only-assembler`, yielding A.
2. Nucleotide SAUTE 1.3.0_2 used A as its target with `--extend_ends --min_hit_len 1` and all 95,619,094 Illumina pairs from the same run. It returned 32 paths. B had the exact end overlap. C was the longest. No path contained all of A or its full translated target. No long reads entered this search.
3. GeneMarkS-T 5.1 ran separately on A, B and C with `--prok --gcode 11 --strand both`. The short inputs used heuristic models. Protein sequences preserve GeneMark translations, including alternative start codons as translated, with the terminal stop omitted.
4. HHsearch 3.2.0 searched each prediction against 13,100 arCOG profiles (`ar18.ar14`). The 5 without qualifying hits were searched against 51,275 CDD profiles (`cdd.250308`). We retained the first ranked hit with probability ≥95% and E ≤ 0.001. The [hit table](arCOG_hits.tsv) contains 86 arCOG alignments at E ≤ 0.001 and flags which passed the probability cutoff. CDD returned no alignments at this E-value. Each completed search reported the expected number of profiles.

The run’s submitted taxon alone cannot establish which organism each sequence came from.
