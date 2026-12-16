# Reverse transcriptase neighborhoods in *Siboglinum fiordicum*

The original BLASTX screen selected 693 segments near 475 reverse-transcriptase loci because each aligned to a protein labeled viral in Swiss-Prot. The counts include the chromosome 7 control (case 342), which has independent L-polymerase domain evidence. The panels document those alignments. The screen did not establish viral ancestry for the other segments or show that the neighboring RT integrated them.

Cases **391** and **412** are excluded from the viral candidate list. In case 391 the closest ClusteredNR match was an uncharacterized oyster protein (176.8 bits), well above the Swiss-Prot baculovirus hit (50.4 bits). All 140 member records of the top 100 reported clusters were assigned to animals. Of the 100 representative titles, 99 describe uncharacterized, hypothetical, or unnamed proteins. The top three homologs have a predicted exonuclease-like domain. Function and evolutionary origin remain unresolved. [Case 391 BLAST report](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=HV0HMAM6016) · [NCBI domain cd22343](https://www.ncbi.nlm.nih.gov/Structure/cdd/cd22343)

For case 391, ESMFold predicted the 379-aa oyster hit `XP_062578651.1`. Mean confidence was 74/100 overall and 91/100 for oyster residues 147–343, the 197-residue interval aligned to the worm. Foldseek paired 153 positions in this interval to the experimental bacterial alkaline exonuclease 3SYY (E = 1.53 × 10⁻¹⁰) and 155 to phage lambda exonuclease 3SLP (E = 2.45 × 10⁻⁸). The leading AlphaFold/UniProt50 hit was another mollusc, *Mytilus coruscus* (oyster residues 18–371, E = 2.21 × 10⁻³⁶). The oyster model supports an exonuclease-like fold. Enzymatic activity and the ancestry of the worm fragment remain undetermined. [Foldseek results](https://search.foldseek.com/result/QtCVuQI9fMJw9g-7ILKAZD1e_5SmmBro48hjdg/0) · [Bacterial exonuclease structure](https://www.rcsb.org/structure/3SYY) · [Phage exonuclease structure](https://www.rcsb.org/structure/3SLP)

In case 412 a cellular kinase scored 468 bits against 103 bits for the viral kinase. Case **447** retains evidence of iridovirus similarity (76.6 bits, E = 4.82 × 10⁻¹³, 95% worm-fragment coverage).

Of 693 cases, 4 have a stronger viral match, 686 have a stronger cellular match, and 3 remain unresolved. Identical query sequences were searched once; the counts include repeated segments and the original chromosome 7 control. The review uses a winning E-value ≤ 10 and requires the two strongest opposing alignments to overlap at least 50% of the shorter aligned worm interval when both groups are represented. At E ≤ 0.001, all four viral winners persist and 29 cellular winners fall below the evidence threshold. The viral leaders are cases 259, 342 (original control), 447 and 685. Case 259 leads by only 0.7 bits. Each row includes both scores, query and subject coordinates, the subject length, and the reason for its classification. [Download all 693 ClusteredNR case calls](clustered_nr_case_review.tsv)

[Full report with all 693 sequence alignments (PDF)](../../reports/s_fiordicum_rt_assembly_comparison.pdf) · [All reference hits (compressed TSV)](../../reports/s_fiordicum_rt_all_viral_hits.tsv.gz)


## Chromosome 7 comparison with *Spirobrachia grandis*

[Open the interactive nucleotide alignment](https://raw.githack.com/NLM-DIR/deepclust-retrieval/main/figures/s_fiordicum_rt_neighborhoods/s_fiordicum_spirobrachia_alignment.html) · [Alignment coordinates (TSV)](s_fiordicum_spirobrachia_alignments.tsv)

The 200,519-bp chromosome 7 interval produced 48 local DNA alignments against the primary *S. grandis* assembly. None crossed the 519-bp ORF. The nearest upstream match ended 77.2 kb before the ORF on the query and mapped to *S. grandis* chromosome 1. The nearest downstream match began 42.8 kb beyond the ORF and mapped to chromosome 5. The corresponding site remains unresolved. Select a match to see the two genomic intervals and their base-by-base alignment.

## Case 458 in the periwinkle

**The integrase-like gene is on periwinkle LG6 at 49,775,010–49,776,089 (+). No RT was detected in this 21,080-bp window** using the project’s 462-aa RT as a TBLASTN query (E ≤ 0.001). A more divergent RT could escape this single-query search. The RT in the fly Pol diagram below belongs to the fruit fly protein.

![Periwinkle genomic map with the integrase-like gene labeled and no RT detected in the tested window.](case_458_periwinkle_neighborhood.png)

The upstream region at 49,774,102–49,774,854 (−) matches residues 109–359 of the integrase-like protein (94.4% identity, E = 2.03 × 10⁻¹⁵⁸). This is an unannotated partial match. A nucleotide self-alignment pairs 49,769,489–49,774,804 with the reverse complement of 49,775,384–49,780,698 (99.91% identity over 5,316 alignment columns). The arms contain the oppositely oriented proteins KAK7097947.1 and KAK7097949.1, identical at 434 of 436 amino acid positions. Their function and the boundaries of any mobile element remain unresolved. [NCBI nucleotide interval](https://www.ncbi.nlm.nih.gov/nuccore/JBAMIC010000013.1?from=49765010&to=49786089)


KAK7097948.1 is a **likely retrotransposon-related integrase** in the periwinkle genome. Its fold occurs in both retrotransposons and retroviruses; its evolutionary origin remains unresolved. Of the 135 periwinkle residues in the case 458 interval, 131 pair with the annotated integrase catalytic domain of fly transposon 412. None pair with its RT domain. The tracks use separate residue scales. The shaded band connects the endpoints of the Foldseek alignment. [UniProt domain annotations](https://www.uniprot.org/uniprotkb/P10394/entry) · [Foldseek alignments](https://search.foldseek.com/result/dS42WIjqNpI277GdptG0tUKPqAn_5UGSyicDzw/0)

![Fly Pol and periwinkle protein with their aligned intervals. The worm-matched segment overlaps fly integrase, while reverse transcriptase is outside the alignment.](case_458_periwinkle_integrase.png)

## Clipping at the chromosome 7 EVE

[Clipping histogram with the 60-bp cutoff for both technologies](chr7_eve_clipping_histogram.png) · [Six-run clipping counts](chr7_eve_clipping_distribution.tsv)

For each regional primary alignment, sum soft- and hard-clipped bases at both ends. At most 60 clipped bases are allowed for both HiFi and Hi-C, regardless of read length. The histogram includes split-tagged primaries. A separate whole-genome placement check measures how many of the passing reads map back to the 519-bp EVE.

| Technology | Regional candidates | Pass ≤60 bp | Passing reads with genome primary at EVE | Of those, MAPQ ≥30 | MAPQ ≥30 EVE reads excluded by clipping |
|---|---:|---:|---:|---:|---:|
| PacBio HiFi | 127 | 71 | 71 | 71 | 5 |
| Hi-C | 1,384 | 954 | 954 | 953 | 102 |

The histogram uses the original six runs for which the whole-genome placement comparison was performed. ERR14209167 is included under its BioProject, and its BioSample identifies *Elysia crispata*. The separate nine-run BAM release retains alignments overlapping the EVE with **fewer than 60** clipped bases summed over both ends (CIGAR S + H). An alignment at exactly 60 bp contributes to the historical ≤60 histogram group and is excluded from the FTP BAMs. [Nine-run release notes](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/tolstoy_PRJEB85183_chr7_55839189_55959755/README.txt)

## Primary chromosome 1

- [Segments 1–16](primary_chromosome_1_001-016.png)
- [Segments 17–32](primary_chromosome_1_017-032.png)
- [Segments 33–48](primary_chromosome_1_033-048.png)
- [Segments 49–64](primary_chromosome_1_049-064.png)
- [Segments 65–69](primary_chromosome_1_065-069.png)

## Primary chromosome 2

- [Segments 1–16](primary_chromosome_2_001-016.png)
- [Segments 17–32](primary_chromosome_2_017-032.png)
- [Segments 33–48](primary_chromosome_2_033-048.png)

## Primary chromosome 3

- [Segments 1–16](primary_chromosome_3_001-016.png)
- [Segments 17–32](primary_chromosome_3_017-032.png)
- [Segments 33–48](primary_chromosome_3_033-048.png)
- [Segments 49–51](primary_chromosome_3_049-051.png)

## Primary chromosome 4

- [Segments 1–16](primary_chromosome_4_001-016.png)
- [Segments 17–32](primary_chromosome_4_017-032.png)
- [Segments 33–48](primary_chromosome_4_033-048.png)
- [Segments 49–59](primary_chromosome_4_049-059.png)

## Primary chromosome 5

- [Segments 1–16](primary_chromosome_5_001-016.png)
- [Segments 17–32](primary_chromosome_5_017-032.png)
- [Segments 33–47](primary_chromosome_5_033-047.png)

## Primary chromosome 6

- [Segments 1–16](primary_chromosome_6_001-016.png)
- [Segments 17–32](primary_chromosome_6_017-032.png)
- [Segments 33–33](primary_chromosome_6_033-033.png)

## Primary chromosome 7

- [Segments 1–16](primary_chromosome_7_001-016.png)
- [Segments 17–32](primary_chromosome_7_017-032.png)
- [Segments 33–45](primary_chromosome_7_033-045.png)

## Primary chromosome 8

- [Segments 1–16](primary_chromosome_8_001-016.png)
- [Segments 17–21](primary_chromosome_8_017-021.png)

## Primary chromosome 9

- [Segments 1–16](primary_chromosome_9_001-016.png)
- [Segments 17–30](primary_chromosome_9_017-030.png)

## Primary chromosome 10

- [Segments 1–16](primary_chromosome_10_001-016.png)
- [Segments 17–19](primary_chromosome_10_017-019.png)

## Primary unplaced scaffolds

- [Segments 1–16](primary_unplaced_scaffolds_001-016.png)
- [Segments 17–21](primary_unplaced_scaffolds_017-021.png)

## Alternate unplaced scaffolds

- [Segments 1–16](alternate_unplaced_scaffolds_001-016.png)
- [Segments 17–32](alternate_unplaced_scaffolds_017-032.png)
- [Segments 33–48](alternate_unplaced_scaffolds_033-048.png)
- [Segments 49–64](alternate_unplaced_scaffolds_049-064.png)
- [Segments 65–80](alternate_unplaced_scaffolds_065-080.png)
- [Segments 81–96](alternate_unplaced_scaffolds_081-096.png)
- [Segments 97–112](alternate_unplaced_scaffolds_097-112.png)
- [Segments 113–128](alternate_unplaced_scaffolds_113-128.png)
- [Segments 129–144](alternate_unplaced_scaffolds_129-144.png)
- [Segments 145–160](alternate_unplaced_scaffolds_145-160.png)
- [Segments 161–176](alternate_unplaced_scaffolds_161-176.png)
- [Segments 177–192](alternate_unplaced_scaffolds_177-192.png)
- [Segments 193–208](alternate_unplaced_scaffolds_193-208.png)
- [Segments 209–224](alternate_unplaced_scaffolds_209-224.png)
- [Segments 225–240](alternate_unplaced_scaffolds_225-240.png)
- [Segments 241–250](alternate_unplaced_scaffolds_241-250.png)

Positions are 1-based and inclusive. The panel numbering restarts for each group. The primary and alternate assemblies come from the same BioSample.
