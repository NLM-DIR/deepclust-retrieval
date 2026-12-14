# S_EVE/I_EVE tree with STAT-guided LOGAN proteins

This tree retains the existing **2,907 proteins** and both query rows, and adds
**145 of 151 Prodigal proteins** found in the distance-limited STAT search.
Green squares in the NEW column mark previous MGnify and LOGAN additions; red
squares mark the proteins from this STAT-guided search. The original tree and
alignment are retained separately in the [LOGAN tree directory](../logan/).
As in that tree, each LOGAN protein label shows the protein identifier once,
followed by the ENA study title shortened to 75 characters. For the new
proteins, the rendering omits the redundant `run|` prefix; the complete stored
identifier remains unchanged in the tree, alignment and sequence files. The
[protein-to-SRA metadata table](logan_protein_sra_metadata.tsv) retains the full
study titles and other available sample annotations.

The added proteins pass the required `xD[DN]x` motif at S_EVE-projected
positions 116–119. The other six predicted proteins are not included; their
motif decisions are recorded alongside the 145 retained proteins in
[`motif_decisions.tsv`](motif_decisions.tsv). I_EVE remains in the tree as a
query without the motif requirement. Identical or partial predicted proteins
from distinct runs remain separate rows, preserving their identifiers.

The STAT-guided search compared candidates at distance at most 0.05, using
top-100 taxon profiles. It searched **2,600 runs**, found hits in **148 runs**,
and returned **245 TBLASTN alignments** and **151 same-strand overlapping
Prodigal proteins**. The candidate filter required a positive v1.2 contig
count and no positive v1.0 contig count; missing v1.0 statistics do not prove
absence from v1.0. A TBLASTN hit and predicted ORF are candidate evidence, not
proof of function. See the [STAT method and its limitations](../../../docs/sra-stat-logan-hit-profiles.md)
for the ranking, source and search details.

- [Current tree with these STAT entries and the later filtered additions](../logan_stat_evalue_lt1/query_anchored.tree.png)
- [Newick tree](query_anchored.tree.nwk)
- [Query-anchored alignment](query_anchored.a3m)
- [Motif decisions for all 151 predicted proteins](motif_decisions.tsv)

The full predicted protein FASTAs and matching full-contig FASTAs are retained
outside the repository alongside the earlier LOGAN sequence files.
