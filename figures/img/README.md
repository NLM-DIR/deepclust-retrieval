# IMG scaffold-length distributions by model

Ten smallest nonzero IMG model selections in the completed full-cluster hit set. Each unique protein/scaffold relationship contributes once per model. Multiple matching proteins on one scaffold contribute separately; unmapped proteins do not enter the histogram. These are metadata lengths, not nucleotide-download totals.

The combined figure uses the MGnify log/log histogram and descriptive declining-tail fit, with the same fit limitations. All models were mapped through one combined batch input using permanent IMG caches. Model annotations describe sequence families, not proven functions for every matching protein.

| Model / graph | Model description | Reference |
|---|---|---|
| [Rep_2](all_models_scaffold_lengths.png) | Plasmid replication-protein family; associated with replication rather than a specific integration mechanism. | [PF01719.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01719/) |
| [TnpA](all_models_scaffold_lengths.png) | Tyrosine-recombinase subgroup related to the Tn554 transposase; this specific HMM does not represent every protein named TnpA. [YR study][yr]. | [SM001442](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=TnpA) |
| [Candidate](all_models_scaffold_lengths.png) | Xer-related tyrosine recombinases originally characterized in candidate bacterial phyla; “Candidate” is the subgroup name. | [SM001447](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Candidate) |
| [Arch2](all_models_scaffold_lengths.png) | Archaeal tyrosine-recombinase subgroup including the halovirus SNJ2 integrase. [YR study][yr]. | [SM001456](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Arch2) |
| [Gemini_AL1](all_models_scaffold_lengths.png) | Catalytic domain of geminivirus Rep proteins, associated with viral DNA replication. | [PF00799.19](https://www.ebi.ac.uk/interpro/entry/pfam/PF00799/) |
| [Int_Brujita](all_models_scaffold_lengths.png) | Tyrosine-integrase subgroup represented by Brujita and related mycobacteriophages. [YR study][yr]. | [SM001449](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Brujita) |
| [Arch1](all_models_scaffold_lengths.png) | Xer-like archaeal tyrosine-recombinase subgroup described in Halobacteria. [YR study][yr]. | [SM001446](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Arch1) |
| [Int_Des](all_models_scaffold_lengths.png) | Desulfovibrio-associated tyrosine-recombinase subgroup; its physiological function was unresolved in the classification study. [YR study][yr]. | [SM001457](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Des) |
| [IntKX](all_models_scaffold_lengths.png) | Tyrosine-integrase subgroup associated with ICEs and pathogenicity islands. [YR study][yr]. | [SM001450](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=IntKX) |
| [Rep_N](all_models_scaffold_lengths.png) | Rep-like catalytic-domain profile associated with replication proteins; distinct from the Rep_1 and Rep_2 profiles. | [PF08724.9](https://www.ebi.ac.uk/interpro/entry/pfam/PF08724/) |

Counts, distributions, provenance and output checksums are in the [canonical evidence](../../data/project-evidence.json), record `IMG_ten_smallest_model_lengths_20261116`. The [IMG PDF](../../reports/sections/08-img-m.pdf) documents project-type coverage and the mapping route.

[khedkar]: https://doi.org/10.1093/nar/gkac163
[yr]: https://link.springer.com/article/10.15252/msb.20209880
[promge]: https://promge.embl.de/documentation.cgi
[tnpb]: https://www.nature.com/articles/s41586-021-04058-1
