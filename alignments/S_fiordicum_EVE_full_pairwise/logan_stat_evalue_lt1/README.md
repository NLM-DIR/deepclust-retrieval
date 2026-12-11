# S_EVE tree with new TBLASTN E-value < 1 proteins

The previous tree is retained and 131 new protein accessions are added in blue. Of 847 motif-passing proteins, 145 were already in the previous tree and 571 of the 702 new accessions did not have an overlapping S_EVE or I_EVE TBLASTN hit with E-value strictly below 1. Green and red marks retain their previous meaning. This cutoff applies only to the newly added proteins. Motif test: xD[DN]x at S_EVE positions 116–119 using cutoff-free local BLOSUM62 alignment.

[Tree and alignment](query_anchored.tree.png) · [Newick](query_anchored.tree.nwk) · [Alignment](query_anchored.a3m) · [New proteins](new_proteins.faa) · [Decisions](accession_decisions.tsv)

The search covered all 2,600 first-round and all 402 second-round candidate runs. Of the 131 blue proteins, 128 came from 112 second-round runs and three from first-round runs. The E-value criterion is the best overlapping hit to either S_EVE or I_EVE.

Blue protein hit-strength bars use DIAMOND bit scores against S_EVE, using the same 13.9–72.8 scale as the previous tree. One score, 13.1, falls below the scale and is displayed at zero. Exact scores are in [new_protein_scores.tsv](new_protein_scores.tsv).

Blue protein labels include ENA study titles, shortened to 75 characters using the same format as the earlier red entries. Full study and sample descriptions for all 131 blue proteins are in [blue_protein_sra_metadata.tsv](blue_protein_sra_metadata.tsv).
