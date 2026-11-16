# IMG scaffold lengths by model

[Open the combined ten-model PNG](all_models_scaffold_lengths.png)

The ten smallest nonzero IMG model selections from the full-cluster search appear in one image, ordered by decreasing selected-protein count. Each distinct protein/scaffold relationship contributes once per model; two proteins sharing one scaffold contribute twice. Both axes use logarithmic scales. Orange lines describe the declining histogram tail; they are not formal power-law fits. Genomic scaffolds and transcript contigs are included. These are verified metadata lengths, not nucleotide-download totals.

Proteins without verified positive lengths are excluded from the histogram and remain visible in each panel's mapped/selected counts. Model descriptions identify sequence families, not experimentally established function for every hit.

| Panel / model | Model description | Reference |
|---|---|---|
| [1. Rep_2](all_models_scaffold_lengths.png) | Plasmid replication-protein family; associated with replication rather than a specific integration mechanism. | [PF01719.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01719/) |
| [2. TnpA](all_models_scaffold_lengths.png) | Tyrosine-recombinase subgroup related to the Tn554 transposase; this specific HMM does not represent every protein named TnpA. [YR study][yr]. | [SM001442](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=TnpA) |
| [3. Candidate](all_models_scaffold_lengths.png) | Xer-related tyrosine recombinases originally characterized in candidate bacterial phyla; “Candidate” is the subgroup name. | [SM001447](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Candidate) |
| [4. Arch2](all_models_scaffold_lengths.png) | Archaeal tyrosine-recombinase subgroup including the halovirus SNJ2 integrase. [YR study][yr]. | [SM001456](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Arch2) |
| [5. Gemini_AL1](all_models_scaffold_lengths.png) | Catalytic domain of geminivirus Rep proteins, associated with viral DNA replication. | [PF00799.19](https://www.ebi.ac.uk/interpro/entry/pfam/PF00799/) |
| [6. Int_Brujita](all_models_scaffold_lengths.png) | Tyrosine-integrase subgroup represented by Brujita and related mycobacteriophages. [YR study][yr]. | [SM001449](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Brujita) |
| [7. Arch1](all_models_scaffold_lengths.png) | Xer-like archaeal tyrosine-recombinase subgroup described in Halobacteria. [YR study][yr]. | [SM001446](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Arch1) |
| [8. Int_Des](all_models_scaffold_lengths.png) | Desulfovibrio-associated tyrosine-recombinase subgroup; its physiological function was unresolved in the classification study. [YR study][yr]. | [SM001457](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Des) |
| [9. IntKX](all_models_scaffold_lengths.png) | Tyrosine-integrase subgroup associated with ICEs and pathogenicity islands. [YR study][yr]. | [SM001450](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=IntKX) |
| [10. Rep_N](all_models_scaffold_lengths.png) | Rep-like catalytic-domain profile associated with replication proteins; distinct from the Rep_1 and Rep_2 profiles. | [PF08724.9](https://www.ebi.ac.uk/interpro/entry/pfam/PF08724/) |

Counts, source fingerprints and fit parameters are preserved in [project evidence](../../data/project-evidence.json), record `IMG_combined_model_length_figure_20261116`. The plotting procedure is [plot_img_model_lengths.py](../../scripts/deepclust/plots/plot_img_model_lengths.py); layout and paths are supplied through [external configuration](../../config/img-model-lengths.example.json).

[khedkar]: https://doi.org/10.1093/nar/gkac163
[yr]: https://link.springer.com/article/10.15252/msb.20209880
[promge]: https://promge.embl.de/documentation.cgi
[tnpb]: https://www.nature.com/articles/s41586-021-04058-1

## Complete project comparison

[Open the paired RNA/DNA comparison](paired_RNA_DNA_scaffold_lengths.png).

The figure covers complete projects from two sample labels in the same AR20 study, using IMG's official scaffold-count and length-distribution pages. It is not a selection of HMM hits. Native bin boundaries differ by project; no within-bin lengths are invented. See the [IMG PDF](../../reports/sections/08-img-m.pdf) for the table, source links and interpretation, and the [canonical evidence](../../data/project-evidence.json) for numerical data and fingerprints.

Reproduce metadata extraction with `scripts/deepclust/providers/img/img_project_statistics.py --config CONFIG`, then render with `scripts/deepclust/plots/plot_img_project_lengths.py --config CONFIG`. Pass project IDs, paths and plot settings in external configuration.

## Original mapped-scaffold distribution

[Open the original IMG/M mapped-scaffold histogram](IMG_mapped_scaffold_lengths.png). This separate selection is documented in the [IMG retrieval guide](../../docs/img-scaffold-retrieval.md).
