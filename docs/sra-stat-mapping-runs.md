# STAT distances for the two EVE mapping datasets

Each query is one SRA run used for read mapping. For each, distances were calculated against 42,125,485 other usable SRA STAT profiles, without restricting targets to LOGAN. Each run was represented by its 100 highest positive self-count taxa, with ties resolved by smaller taxon ID, then normalized to sum to one. Distances are base-2 Jensen–Shannon distances; a run was excluded from its own comparison. Profiles with conflicting or invalid data were excluded by the previously constructed top-100 dataset.

No target was below the requested distance of 0.05. The closest runs were:

| Query run | Closest other run | Distance |
| --- | --- | ---: |
| ERR14209164 | ERR14209166 | 0.102655 |
| ERR14209166 | ERR14209164 | 0.102655 |
| ERR14209167 | ERR14209164 | 0.125960 |
| ERR14224644 | SRR29701899 | 0.378683 |
| ERR14224646 | ERR14224647 | 0.260346 |
| ERR14224647 | ERR13621438 | 0.241014 |
| SRR22764646 | SRR22764644 | 0.473938 |

The red dashed line in each histogram marks 0.05. Bins span the complete 0–1 range and count all usable target runs, including those with no shared top-100 taxa.

![Distance histograms for mapping runs](../figures/sra_stat_mapping_run_distance_histograms.png)
