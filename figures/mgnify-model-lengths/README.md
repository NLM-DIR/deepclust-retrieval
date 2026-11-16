# MGnify scaffold-length distributions

Full cluster-member HMM hits, grouped by model. Each scaffold is counted once per linked matching protein. The PNGs show logarithmic length/count axes and the declining-tail regression when the sample supports it.

The MGnify release is `2026_07`; these are metadata lengths, not DNA-download totals. See the [MGnify report](../../reports/sections/10-mgnify.pdf) for release provenance, all-model linked/missing counts, methods and validation limits.

## What the models describe

Descriptions below refer to the **HMM family or domain**, not an experimentally established function for every matching protein. The collection includes integrases, transposases, relaxases, replication proteins, nucleases and cellular recombinases. A protein can match several models; an HMM hit alone does not determine the surrounding mobile-element type. proMGE combines markers with genomic context for that purpose. [proMGE methods][promge].

For the 42 Pfam-derived profiles, descriptions and versioned accessions follow the `ACC`/`DESC` fields in the supplied `bork.68subfam.hmm.gz`; links lead to the current Pfam entry. The other 26 model names were checked against SMART. The collection is consistent with the 68-marker framework described by [Khedkar et al.][khedkar]; this name/annotation correspondence does not establish byte-for-byte identity with a published HMM release. Historical model names are preserved.

**Abbreviations:** MGE, mobile genetic element; ICE, integrative conjugative element; IS, insertion sequence; DDE/DEDD and PD-(D/E)XK, nuclease catalytic-motif families; HUH, histidine–hydrophobic residue–histidine nuclease family. Numerical suffixes on related Pfam models distinguish profiles and do not necessarily imply different biological functions.

## Full cluster-member hits

Click a model name to open its scaffold-length PNG. The order is unchanged (decreasing number of selected MGnify proteins).

| Model / graph | Description | Model reference |
|:--|:--|:--|
| [Phage_integrase](Phage_integrase_MGnify_full_scaffold_lengths.png) | Tyrosine-recombinase integrase family, including phage integrases; a match alone does not identify a phage. | [PF00589.21](https://www.ebi.ac.uk/interpro/entry/pfam/PF00589/) |
| [rve](rve_MGnify_full_scaffold_lengths.png) | DDE-type integrase catalytic core, shared by integrases and related transposases. | [PF00665.25](https://www.ebi.ac.uk/interpro/entry/pfam/PF00665/) |
| [DDE_Tnp_1](DDE_Tnp_1_MGnify_full_scaffold_lengths.png) | DDE catalytic domain of a transposase; identifies a sequence family involved in DNA transposition. | [PF01609.20](https://www.ebi.ac.uk/interpro/entry/pfam/PF01609/) |
| [ser_lsr](ser_lsr_MGnify_full_scaffold_lengths.png) | Large serine recombinases involved in site-specific integration and excision of phages and integrative conjugative elements (ICEs). | [SM001436](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=ser_lsr) |
| [rve_3](rve_3_MGnify_full_scaffold_lengths.png) | Additional integrase-core profile in the rve/DDE group; the suffix distinguishes the profile, not an MGE category. | [PF13683.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13683/) |
| [Relaxase](Relaxase_MGnify_full_scaffold_lengths.png) | DNA mobilisation nuclease domain of relaxases, which initiate transfer of DNA during conjugation. | [PF03432.13](https://www.ebi.ac.uk/interpro/entry/pfam/PF03432/) |
| [DDE_Tnp_IS66](DDE_Tnp_IS66_MGnify_full_scaffold_lengths.png) | IS66-family transposase domain, associated with movement of insertion sequences. | [PF03050.13](https://www.ebi.ac.uk/interpro/entry/pfam/PF03050/) |
| [Transposase_20](Transposase_20_MGnify_full_scaffold_lengths.png) | Transposase-family domain associated with IS116, IS110 and IS902 elements. | [PF02371.15](https://www.ebi.ac.uk/interpro/entry/pfam/PF02371/) |
| [DEDD_Tnp_IS110](DEDD_Tnp_IS110_MGnify_full_scaffold_lengths.png) | IS110-associated transposase profile in the DEDD group; retains the historical model name used in this scan. | [PF01548.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01548/) |
| [Transposase_mut](Transposase_mut_MGnify_full_scaffold_lengths.png) | Mutator-family transposase profile, associated with DNA transposition. | [PF00872.17](https://www.ebi.ac.uk/interpro/entry/pfam/PF00872/) |
| [Int_Tn916](Int_Tn916_MGnify_full_scaffold_lengths.png) | Tyrosine integrases of the Tn916-related subgroup, occurring in ICEs and phages. | [SM001455](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Tn916) |
| [rve_2](rve_2_MGnify_full_scaffold_lengths.png) | Another integrase-core domain profile in the rve/DDE group; it is distinct from the rve and rve_3 HMMs. | [PF13333.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13333/) |
| [Int_CTnDOT](Int_CTnDOT_MGnify_full_scaffold_lengths.png) | Tyrosine integrases related to CTnDOT, associated with conjugative and mobilizable elements. | [SM001454](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_CTnDOT) |
| [DDE_Tnp_1_6](DDE_Tnp_1_6_MGnify_full_scaffold_lengths.png) | Distinct DDE transposase-domain profile; the numerical suffix is a profile label, not a separate biochemical mechanism. | [PF13751.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13751/) |
| [DDE_Tnp_ISL3](DDE_Tnp_ISL3_MGnify_full_scaffold_lengths.png) | ISL3-associated transposase profile; its embedded Pfam description is simply “Transposase”. | [PF01610.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01610/) |
| [PDDEXK_2](PDDEXK_2_MGnify_full_scaffold_lengths.png) | Transposase-associated nuclease family with the PD-(D/E)XK catalytic motif. | [PF12784.6](https://www.ebi.ac.uk/interpro/entry/pfam/PF12784/) |
| [OrfB_IS605](OrfB_IS605_MGnify_full_scaffold_lengths.png) | IS200/IS605-associated OrfB/TnpB family. The historical HMM says “Probable transposase”; characterized TnpB proteins can instead act as RNA-guided DNA nucleases. [Experimental study][tnpb]. | [PF01385.18](https://www.ebi.ac.uk/interpro/entry/pfam/PF01385/) |
| [Mob_Pre](Mob_Pre_MGnify_full_scaffold_lengths.png) | Plasmid recombination/mobilisation enzyme family, associated with DNA processing in mobile plasmids. | [PF01076.18](https://www.ebi.ac.uk/interpro/entry/pfam/PF01076/) |
| [MobA_MobL](MobA_MobL_MGnify_full_scaffold_lengths.png) | MobA/MobL mobilisation-protein family, associated with plasmid DNA transfer. | [PF03389.14](https://www.ebi.ac.uk/interpro/entry/pfam/PF03389/) |
| [huh_y1](huh_y1_MGnify_full_scaffold_lengths.png) | HUH nuclease subgroup with one catalytic tyrosine; catalyses site-specific DNA cleavage and joining. | [SM001465](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=huh_y1) |
| [DDE_Tnp_IS240](DDE_Tnp_IS240_MGnify_full_scaffold_lengths.png) | IS240-associated DDE-domain profile; the embedded annotation specifies the catalytic-domain family rather than a precise host element. | [PF13610.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13610/) |
| [DDE_3](DDE_3_MGnify_full_scaffold_lengths.png) | DDE-superfamily endonuclease profile; a distinct nuclease/transposition-associated sequence family. | [PF13358.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13358/) |
| [Xer](Xer_MGnify_full_scaffold_lengths.png) | Tyrosine recombinases that resolve chromosome dimers in bacteria and archaea; principally a chromosome-maintenance family. | [SM001453](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Xer) |
| [huh_y2](huh_y2_MGnify_full_scaffold_lengths.png) | HUH nuclease subgroup with two catalytic tyrosines; catalyses site-specific DNA cleavage and joining. | [SM001464](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=huh_y2) |
| [DDE_Tnp_1_4](DDE_Tnp_1_4_MGnify_full_scaffold_lengths.png) | DDE transposase-domain group 1 profile; a separate sequence family within the DDE collection. | [PF13701.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13701/) |
| [DDE_Tnp_1_3](DDE_Tnp_1_3_MGnify_full_scaffold_lengths.png) | Distinct DDE transposase-domain profile; the historical annotation does not assign a narrower biological function. | [PF13612.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13612/) |
| [ser_ce](ser_ce_MGnify_full_scaffold_lengths.png) | Serine-recombinase/resolvase subgroup associated with conjugative elements and transposons; mediates site-specific DNA recombination. | [SM001437](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=ser_ce) |
| [DDE_Tnp_IS1595](DDE_Tnp_IS1595_MGnify_full_scaffold_lengths.png) | ISXO2-like transposase domain, retained under the library's IS1595-associated model name. | [PF12762.6](https://www.ebi.ac.uk/interpro/entry/pfam/PF12762/) |
| [DDE_5](DDE_5_MGnify_full_scaffold_lengths.png) | DDE-superfamily endonuclease profile; distinct from the DDE_1 and DDE_3 profiles. | [PF13546.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13546/) |
| [DDE_Tnp_1_2](DDE_Tnp_1_2_MGnify_full_scaffold_lengths.png) | Distinct DDE transposase-domain profile; marks a sequence family rather than a uniquely specified element type. | [PF13586.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13586/) |
| [cas1](cas1_MGnify_full_scaffold_lengths.png) | Solo Cas1/casposase profile for casposon integration. This library's annotation is “Casposon”, not a generic call of CRISPR immunity. | [SM001431](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=cas1) |
| [Transposase_31](Transposase_31_MGnify_full_scaffold_lengths.png) | Putative YhgA-like transposase family; its transposase assignment is tentative in the embedded annotation. | [PF04754.11](https://www.ebi.ac.uk/interpro/entry/pfam/PF04754/) |
| [DDE_Tnp_4](DDE_Tnp_4_MGnify_full_scaffold_lengths.png) | DDE-superfamily endonuclease/transposase-associated profile; the model is distinct from DDE_Tnp_1. | [PF13359.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13359/) |
| [DDE_Tnp_Tn3](DDE_Tnp_Tn3_MGnify_full_scaffold_lengths.png) | DDE catalytic domain of Tn3-family transposases. | [PF01526.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01526/) |
| [ser_tn](ser_tn_MGnify_full_scaffold_lengths.png) | Serine-recombinase subgroup associated with insertion sequences and transposons; mediates site-specific DNA recombination. | [SM001438](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=ser_tn) |
| [TrwC](TrwC_MGnify_full_scaffold_lengths.png) | TrwC-family relaxase domain, associated with DNA processing for conjugative transfer. | [PF08751.10](https://www.ebi.ac.uk/interpro/entry/pfam/PF08751/) |
| [Int_SXT](Int_SXT_MGnify_full_scaffold_lengths.png) | Tyrosine-integrase subgroup found in SXT-related ICEs and in phages. | [SM001440](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_SXT) |
| [DDE_Tnp_ISAZ013](DDE_Tnp_ISAZ013_MGnify_full_scaffold_lengths.png) | Rhodopirellula-associated transposase DDE-domain profile; this historical name does not restrict the taxonomy of matching proteins. | [PF07592.10](https://www.ebi.ac.uk/interpro/entry/pfam/PF07592/) |
| [DDE_Tnp_2](DDE_Tnp_2_MGnify_full_scaffold_lengths.png) | Putative archaeal ISC1217 transposase profile; the functional assignment remains tentative in the embedded annotation. | [PF04693.11](https://www.ebi.ac.uk/interpro/entry/pfam/PF04693/) |
| [Integron](Integron_MGnify_full_scaffold_lengths.png) | Integron tyrosine integrases, responsible for recombination of gene cassettes in integron platforms. | [SM001444](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Integron) |
| [Tn7_Tnp_TnsA_N](Tn7_Tnp_TnsA_N_MGnify_full_scaffold_lengths.png) | N-terminal endonuclease domain of Tn7 TnsA; a component of the transposition machinery, not a complete autonomous transposase. | [PF08722.10](https://www.ebi.ac.uk/interpro/entry/pfam/PF08722/) |
| [Int_P2](Int_P2_MGnify_full_scaffold_lengths.png) | Tyrosine-integrase subgroup represented by proteobacterial phage P2/HP1 integrases; also includes Rci recombinases. [YR study][yr]. | [SM001458](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_P2) |
| [DDE_1](DDE_1_MGnify_full_scaffold_lengths.png) | DDE-superfamily endonuclease profile; the broad domain annotation does not identify a unique mobile-element type. | [PF03184.18](https://www.ebi.ac.uk/interpro/entry/pfam/PF03184/) |
| [Rep_2](Rep_2_MGnify_full_scaffold_lengths.png) | Plasmid replication-protein family; associated with replication rather than a specific integration mechanism. | [PF01719.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01719/) |
| [DDE_Tnp_1_5](DDE_Tnp_1_5_MGnify_full_scaffold_lengths.png) | Distinct DDE transposase-domain profile; no narrower function is assigned by its embedded description. | [PF13737.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13737/) |
| [RitC](RitC_MGnify_full_scaffold_lengths.png) | Tyrosine recombinase C in recombinases-in-trio (RIT) transposable elements. | [SM001441](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=RitC) |
| [DDE_Tnp_IS1](DDE_Tnp_IS1_MGnify_full_scaffold_lengths.png) | IS1-family transposase profile, associated with insertion-sequence transposition. | [PF03400.12](https://www.ebi.ac.uk/interpro/entry/pfam/PF03400/) |
| [Rep_1](Rep_1_MGnify_full_scaffold_lengths.png) | Replication-protein family represented in the HUH-related marker collection. | [PF01446.16](https://www.ebi.ac.uk/interpro/entry/pfam/PF01446/) |
| [RitB](RitB_MGnify_full_scaffold_lengths.png) | Tyrosine recombinase B in recombinases-in-trio (RIT) transposable elements. | [SM001451](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=RitB) |
| [RitA](RitA_MGnify_full_scaffold_lengths.png) | Tyrosine recombinase A in recombinases-in-trio (RIT) transposable elements. | [SM001445](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=RitA) |
| [DDE_Tnp_1_7](DDE_Tnp_1_7_MGnify_full_scaffold_lengths.png) | IS4-associated transposase profile; this is the specific family named by the embedded Pfam description. | [PF13843.5](https://www.ebi.ac.uk/interpro/entry/pfam/PF13843/) |
| [DDE_2](DDE_2_MGnify_full_scaffold_lengths.png) | Bacteriophage Mu transposase family, associated with transpositional integration. | [PF02914.14](https://www.ebi.ac.uk/interpro/entry/pfam/PF02914/) |
| [Viral_Rep](Viral_Rep_MGnify_full_scaffold_lengths.png) | Putative viral replication-protein family; the model annotation is tentative and does not itself identify a virus species. | [PF02407.15](https://www.ebi.ac.uk/interpro/entry/pfam/PF02407/) |
| [Phage_GPA](Phage_GPA_MGnify_full_scaffold_lengths.png) | Bacteriophage gene-A replication protein family, involved in phage DNA replication. | [PF05840.12](https://www.ebi.ac.uk/interpro/entry/pfam/PF05840/) |
| [Cyan](Cyan_MGnify_full_scaffold_lengths.png) | Tyrosine-recombinase subgroup associated with cyanobacteria; related to the simple chromosome-maintenance recombinases. [YR study][yr]. | [SM001452](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Cyan) |
| [Int_BPP-1](Int_BPP-1_MGnify_full_scaffold_lengths.png) | Tyrosine-integrase subgroup associated predominantly with phages, including Bordetella phage BPP-1. [YR study][yr]. | [SM001448](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_BPP-1) |
| [Transposase_21](Transposase_21_MGnify_full_scaffold_lengths.png) | Tnp2 transposase-family profile; the name denotes this sequence family, not all proteins called Tnp2. | [PF02992.13](https://www.ebi.ac.uk/interpro/entry/pfam/PF02992/) |
| [TnpR](TnpR_MGnify_full_scaffold_lengths.png) | In this library, a tyrosine-recombinase subgroup associated with Tn4401-related transposons. [YR study][yr]. | [SM001443](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=TnpR) |
| [Int_Brujita](Int_Brujita_MGnify_full_scaffold_lengths.png) | Tyrosine-integrase subgroup represented by Brujita and related mycobacteriophages. [YR study][yr]. | [SM001449](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Brujita) |
| [Myc](Myc_MGnify_full_scaffold_lengths.png) | Named tyrosine-recombinase subgroup; its specific physiological role is not assigned by the SMART annotation. | [SM001459](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Myc) |
| [Arch2](Arch2_MGnify_full_scaffold_lengths.png) | Archaeal tyrosine-recombinase subgroup including the halovirus SNJ2 integrase. [YR study][yr]. | [SM001456](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Arch2) |
| [Gemini_AL1](Gemini_AL1_MGnify_full_scaffold_lengths.png) | Catalytic domain of geminivirus Rep proteins, associated with viral DNA replication. | [PF00799.19](https://www.ebi.ac.uk/interpro/entry/pfam/PF00799/) |
| [TnpA](TnpA_MGnify_full_scaffold_lengths.png) | Tyrosine-recombinase subgroup related to the Tn554 transposase; this specific HMM does not represent every protein named TnpA. [YR study][yr]. | [SM001442](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=TnpA) |
| [Candidate](Candidate_MGnify_full_scaffold_lengths.png) | Xer-related tyrosine recombinases originally characterized in candidate bacterial phyla; “Candidate” is the subgroup name. | [SM001447](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Candidate) |
| [IntKX](IntKX_MGnify_full_scaffold_lengths.png) | Tyrosine-integrase subgroup associated with ICEs and pathogenicity islands. [YR study][yr]. | [SM001450](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=IntKX) |
| [Arch1](Arch1_MGnify_full_scaffold_lengths.png) | Xer-like archaeal tyrosine-recombinase subgroup described in Halobacteria. [YR study][yr]. | [SM001446](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Arch1) |
| [Int_Des](Int_Des_MGnify_full_scaffold_lengths.png) | Desulfovibrio-associated tyrosine-recombinase subgroup; its physiological function was unresolved in the classification study. [YR study][yr]. | [SM001457](https://smart.embl.de/smart/do_annotation.pl?DOMAIN=Int_Des) |
| [Rep_N](Rep_N_MGnify_full_scaffold_lengths.png) | Rep-like catalytic-domain profile associated with replication proteins; distinct from the Rep_1 and Rep_2 profiles. | [PF08724.9](https://www.ebi.ac.uk/interpro/entry/pfam/PF08724/) |

## Earlier representative-only selections

These are separate populations; their counts must not be added to the full-member results.

- [Phage_integrase representatives](Phage_integrase_MGnify_scaffold_lengths.png)
- [rve representatives](rve_MGnify_scaffold_lengths.png)

## Sources

- [Khedkar et al. (2022), *Landscape of mobile genetic elements and their antibiotic resistance cargo in prokaryotic genomes*][khedkar] — the 68-marker framework and its interpretation.
- [Smyshlyaev, Bateman & Barabas (2021), *Sequence analysis of tyrosine recombinases allows annotation of mobile genetic elements in prokaryotic genomes*][yr] — named tyrosine-recombinase subgroups and characterized examples.
- The per-row SMART/Pfam links identify the model annotations. SMART descriptions were checked on 16 November 2026; exact historical Pfam versions are those embedded in the supplied library.
- [Karvelis et al. (2021), *Transposon-associated TnpB is a programmable RNA-guided DNA endonuclease*][tnpb] — experimental context for the historical OrfB_IS605 annotation.

[khedkar]: https://doi.org/10.1093/nar/gkac163
[yr]: https://link.springer.com/article/10.15252/msb.20209880
[promge]: https://promge.embl.de/documentation.cgi
[tnpb]: https://www.nature.com/articles/s41586-021-04058-1
