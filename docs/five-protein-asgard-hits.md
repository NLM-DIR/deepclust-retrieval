# Asgard archaeal hits for 13 candidate proteins

**12 of 13 proteins matched an Asgard representative** in NCBI ClusteredNR at BLASTP E ≤ 10. The query set included the three earlier LOGAN50 proteins, the latest DeepClust SRC protein and the nine proteins recovered from IMG dataset 3300056825. Direct matches by source were 3 of 3 LOGAN50, 0 of 1 DeepClust SRC, 9 of 9 IMG. The SRC query had zero additional clusters with an Asgard member.

| Protein | Asgard representatives | Best Asgard accession | Bits | E-value | Query coverage | Best-hit annotation |
|---|---:|---|---:|---:|---:|---|
| `DRR438494_73236_7` | 8 | [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1) | 85.1 | 1.44e-11 | 2.3% | hypothetical protein [Candidatus Harpocratesius repetitus] |
| `SRR26425196_478450_1` | 10 | [MGB1594067.1](https://www.ncbi.nlm.nih.gov/protein/MGB1594067.1) | 175 | 4.51e-43 | 6.4% | ATP-binding protein [Promethearchaeia archaeon] |
| `DRR438509_15730_2` | 1 | [MHA1776181.1](https://www.ncbi.nlm.nih.gov/protein/MHA1776181.1) | 60.5 | 1.49e-04 | 20.4% | hypothetical protein [Promethearchaeota archaeon] |
| `SRC_SRR6266851_7975810` | 0 | — | — | — | — | — |
| `Ga0558119_00262_133712_139876` | 9 | [MIY7228458.1](https://www.ncbi.nlm.nih.gov/protein/MIY7228458.1) | 102 | 1.23e-17 | 28.2% | glycogen debranching protein [Candidatus Sigynarchaeales archaeon] |
| `Ga0558119_00235_229343_252730` | 1,850 | [MHA2096193.1](https://www.ncbi.nlm.nih.gov/protein/MHA2096193.1) | 150 | 1.33e-31 | 23.6% | DUF2341 domain-containing protein [Candidatus Hodarchaeales archaeon] |
| `Ga0558119_17768_2279_13495` | 6 | [MIZ1925747.1](https://www.ncbi.nlm.nih.gov/protein/MIZ1925747.1) | 132 | 3.67e-26 | 20.8% | hypothetical protein [Candidatus Njordarchaeia archaeon] |
| `Ga0558119_00234_149240_155767` | 6,157 | [MHA2428357.1](https://www.ncbi.nlm.nih.gov/protein/MHA2428357.1) | 828 | 0 | 48.1% | beta-ketoacyl synthase N-terminal-like domain-containing protein [Candidatus Hermodarchaeia archaeon] |
| `Ga0558119_15869_100_15969` | 1 | [MIZ1925747.1](https://www.ncbi.nlm.nih.gov/protein/MIZ1925747.1) | 80.9 | 3.21e-10 | 11.6% | hypothetical protein [Candidatus Njordarchaeia archaeon] |
| `Ga0558119_14664_521_14806` | 24 | [MGB1594067.1](https://www.ncbi.nlm.nih.gov/protein/MGB1594067.1) | 296 | 1.33e-84 | 7.6% | ATP-binding protein [Promethearchaeia archaeon] |
| `Ga0558119_00255_280025_286126` | 580 | [MJB7782941.1](https://www.ncbi.nlm.nih.gov/protein/MJB7782941.1) | 424 | 3.70e-120 | 33.8% | SNF2-related protein [Candidatus Njordarchaeia archaeon] |
| `Ga0558119_10807_12105_21551` | 5 | [MJB7780924.1](https://www.ncbi.nlm.nih.gov/protein/MJB7780924.1) | 120 | 1.73e-22 | 27.9% | DUF3638 domain-containing protein [Candidatus Njordarchaeia archaeon] |
| `Ga0558119_00195_157026_163550` | 5,772 | [MHA2428357.1](https://www.ncbi.nlm.nih.gov/protein/MHA2428357.1) | 837 | 0 | 48.4% | beta-ketoacyl synthase N-terminal-like domain-containing protein [Candidatus Hermodarchaeia archaeon] |

A count is the number of distinct matching representative accessions for that query. The table ranks by the highest single alignment bit score, then the lowest E-value. Ties use accession order. Query coverage is the union of the aligned intervals for that representative, including multiple local alignments. A BLAST E-value displayed as 0 is below the program’s reporting precision.

## Which hits overlap the original seed match?

The original five-protein search found only one of the nine IMG proteins with an alignment inside the conserved seed domain. RLI63054.1 residues 2,181–2,237 aligned to IMG protein `Ga0558119_17768_2279_13495` residues 94–157. The table below compares this interval with every direct Asgard representative matched by that IMG protein.

| Asgard accession | Bits | E-value | IMG residues aligned | Overlap with IMG 94–157 (aa) |
|---|---:|---:|---|---:|
| MIZ1925747.1 | 132 | 3.67e-26 | 2106-2884 | 0 |
| MHA1325649.1 | 51.2 | 0.15 | 2010-2163 | 0 |
| MIZ1925882.1 | 48.9 | 0.98 | 1347-1581 | 0 |
| MHA2234127.1 | 47.4 | 0.76 | 3504-3591 | 0 |
| MHA2221699.1 | 47.4 | 2.6 | 3504-3591 | 0 |
| MHZ7584151.1 | 45.4 | 6.1 | 3504-3591 | 0 |

Two LOGAN proteins previously matched the conserved seed region. The following intervals are in LOGAN protein coordinates. Overlap is the number of residues shared by that interval and the union of local alignments to the best Asgard representative.

| LOGAN protein | Seed-matching interval (aa) | Best Asgard representative | Shared residues |
|---|---:|---|---:|
| `DRR438494_73236_7` | 3,265–3,524 | MCF2141045.1 | 85 / 260 |
| `DRR438509_15730_2` | 1,593–1,898 | MHA1776181.1 | 301 / 306 |

For `DRR438509_15730_2`, the sole Asgard match covers 301 of the 306 seed-matching residues. For `DRR438494_73236_7`, the best hit is MCF2141045.1, one of the five original seed proteins. All six Asgard alignments to the IMG candidate lie outside its seed-matching interval.

## Asgard cluster members

A separate lookup tested every hit cluster for a member with an Asgard taxid. In the table below, the alignment score belongs to the representative. The named Asgard member shares a ClusteredNR cluster with that representative and would require its own alignment for a member-specific score.

| Protein | Additional clusters with an Asgard member | Best representative | Bits | E-value | Example Asgard member |
|---|---:|---|---:|---:|---|
| `Ga0558119_00235_229343_252730` | 1 | NIQ07135.1 | 78.6 | 1.41e-09 | NIU84942.1 |
| `Ga0558119_00234_149240_155767` | 43 | RLG16130.1 | 235 | 1.17e-57 | MHA1864860.1 |
| `Ga0558119_00255_280025_286126` | 3 | HUU78166.1 | 200 | 1.43e-47 | MHD7169159.1 |
| `Ga0558119_00195_157026_163550` | 41 | RLG16130.1 | 235 | 8.93e-58 | MHA1864860.1 |

Queries omitted from this second table had zero additional member-only clusters.

## Search and files

BLASTP 2.17.0+ searched the complete December 11, 2026 ClusteredNR build (584,286,262 representatives in 160 shards). Every shard used the full database size of 185,535,049,686 residues. Results were selected for Asgard after scoring at E ≤ 10. The classification follows NCBI taxid 1935183 (Promethearchaeati, the Asgard group) and its descendants in the taxonomy shipped with this build. Direct matches use the taxid on the representative’s own accession in the pinned cluster membership table. BLAST can list multiple taxids for a cluster. The download preserves the reported BLAST taxids and the representative’s taxids separately. The annotation in each row describes the aligned protein or domain. The organism that encoded an IMG or SRC query requires independent evidence. [NCBI Asgard taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=1935183) · [NCBI ClusteredNR documentation](https://blast.ncbi.nlm.nih.gov/doc/blast-help/FAQ.html)

- [Summary for every query, including zeros (TSV)](../data/five-protein-asgard-summary.tsv)
- [All Asgard hits with scores, identity, coordinates, coverage, taxids and annotations (compressed TSV)](../data/five-protein-asgard-hits.tsv.gz)
- [Five-protein search use case](five-protein-homology-search.md)
