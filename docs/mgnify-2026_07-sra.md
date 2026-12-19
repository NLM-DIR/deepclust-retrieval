# MGnify Proteins 2026_07 and public SRA runs

**54 of 51,274 assemblies (0.105%) remain unresolved** after checking the samples of the 761 assemblies that lacked a run link. Public SRA records exist for the same BioSample in 660 cases and for documented parent samples in 47 more. These matches identify possible source reads. Only an assembly-specific record can establish which runs contributed to the assembly.

| Download | Contents |
| --- | --- |
| [Unique SRA run IDs](mgnify-2026_07-runs.txt) | 50,934 distinct runs, sorted, one per line without a header |
| [Assembly and run evidence](mgnify-2026_07-sra.tsv.gz) | 52,090 distinct assembly/run pairs, including every original link and each sample-based candidate |
| [All unresolved assemblies](mgnify-2026_07-unresolved.tsv) | 54 rows with the ERZ, MGnify study, BioProject, BioSample, ENA sample, alias, pipeline version and lookup status |

The denominator counts assemblies in the [MGnify 2026_07 protein metadata](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/). It gives no estimate of the fraction of proteins or reads outside SRA. An unsuccessful public metadata search also cannot establish that a study never deposited its reads.

## How to use the evidence

The compressed TSV has one row per assembly and run. Filter `evidence` to control which links to include. The plain run list includes **all seven classes**.

| Evidence | Assemblies | Pairs | Meaning |
| --- | ---: | ---: | --- |
| `mgnify_v1_run_relationship` | 49,356 | 49,864 | MGnify v1 linked the run |
| `mgnify_v2_run_relationship` | 431 | 431 | MGnify v2 linked the run |
| `ena_run_relationship` | 357 | 420 | ENA linked the run |
| `ena_title_alias_and_sample_verified` | 338 | 338 | Run identified from title or alias with sample support |
| `ena_dated_title_alias_and_sample_verified` | 31 | 31 | Dated title or alias with sample support |
| `same_biosample` | 660 | 715 | Candidate run on the assembly BioSample |
| `parent_biosample` | 47 | 291 | Candidate run on an explicit parent of the coassembly BioSample |
| **Total with evidence** | **51,220** | **52,090** | |

The first five classes reproduce the [original release mapping](src-mgnify-sra-comparison.md) of 50,513 assemblies and 50,201 distinct runs. Among the 741 distinct runs found through samples, eight already occurred elsewhere in the original mapping. The union adds 733 IDs and contains 26,528 SRR, 23,666 ERR and 740 DRR accessions.

Each row preserves the release sample identifiers, pipeline versions and assembly source URL. The last six fields record the MGnify study, assembly and run BioSamples, run BioProject, experiment and library strategy for the new sample checks. These fields are blank for the original mapping. A repeated run can have a different evidence class for each assembly.

## Why the links were missing

The [ENA primary metagenome assembly guide](https://ena-docs.readthedocs.io/en/latest/submit/assembly/metagenome/primary.html) makes `RUN_REF` optional. All 761 assemblies had a BioSample, but their MGnify v2 records lacked a run and a reads study. The ENA analysis records also lacked a run. All 761 BioSamples were present at NCBI.

We searched [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/) by exact BioSample and checked the returned run metadata against [ENA](https://www.ebi.ac.uk/ena/portal/api/). For the 660 direct sample matches, 607 samples had one run, 52 had two, and one had four. We retained all matches. For 47 coassemblies we followed only documented parent relationships. All 237 distinct parent samples had public runs. Some parents recur across coassemblies.

- In [MetaChick](https://www.ebi.ac.uk/metagenomics/studies/MGYS00006750), 340 assemblies matched samples in a separate read project, PRJEB38174. For example, ERZ24773222 and [ERR4096252](https://www.ncbi.nlm.nih.gov/sra/?term=ERR4096252) share [SAMEA6814681](https://www.ncbi.nlm.nih.gov/biosample/28387182).
- The [freshwater study](https://www.nature.com/articles/s41597-021-00910-1) accounts for 267 same-sample matches and all 47 coassemblies. [SAMEA6939398](https://www.ncbi.nlm.nih.gov/biosample/15251308) illustrates the parent relationships.

## Where no public run was found

For these 54 records, searches by the recorded sample and project identifiers returned no public runs in ENA or NCBI SRA. NCBI BioSample links to SRA also returned none. No explicit parent sample resolved them. The [unresolved table](mgnify-2026_07-unresolved.tsv) lists every accession.

| BioProject | MGnify study | Description | Assemblies |
| --- | --- | --- | ---: |
| [PRJEB41646](https://www.ebi.ac.uk/ena/browser/view/PRJEB41646) | MGYS00005692 | Venice Lagoon | 20 |
| [PRJEB72427](https://www.ebi.ac.uk/ena/browser/view/PRJEB72427) | MGYS00006602 | Antarctic phytodetritus | 14 |
| [PRJEB34543](https://www.ebi.ac.uk/ena/browser/view/PRJEB34543) | MGYS00005123 | North Adriatic Ocean Sampling Day | 8 |
| [PRJEB38410](https://www.ebi.ac.uk/ena/browser/view/PRJEB38410) | MGYS00005547 | Chernevaya Taiga soil | 5 |
| [PRJEB92452](https://www.ebi.ac.uk/ena/browser/view/PRJEB92452) | MGYS00006846 | Heavy-metal contaminated soil | 3 |
| [PRJEB37029](https://www.ebi.ac.uk/ena/browser/view/PRJEB37029) | MGYS00005575 | Venice Lagoon pilot | 2 |
| [PRJEB54627](https://www.ebi.ac.uk/ena/browser/view/PRJEB54627) | MGYS00006281 | Ambargasta salt flat soil | 2 |

For the 20 Venice Lagoon samples ERS5426915–ERS5426934, [Banchi and colleagues](https://www.frontiersin.org/journals/marine-science/articles/10.3389/fmars.2021.762292/full) identify MG-RAST and ENA for the metagenomes. Their SRA project PRJNA750327 covers 16S amplicons, so it cannot establish the shotgun assembly inputs.

### Eight unconfirmed station and year matches

The WGS runs in [PRJEB8682](https://www.ebi.ac.uk/ena/browser/view/PRJEB8682) match the station and year in these sample aliases. Each already has an MGnify v1 link to a different assembly with a different ENA sample identifier. We preserved the existing links and left the proposed associations below unconfirmed.

| Alias | Unresolved ERZ | Its sample | Possible run | Already linked ERZ | Linked sample |
| --- | --- | --- | --- | --- | --- |
| OSD21_2014 | ERZ1089240 | ERS3771504 | ERR771023 | ERZ1741310 | ERS667646 |
| OSD47_2014 | ERZ1089241 | ERS3771505 | ERR771002 | ERZ1741314 | ERS667621 |
| OSD48_2014 | ERZ1089242 | ERS3771506 | ERR771001 | ERZ1741363 | ERS667620 |
| OSD49_2014 | ERZ1089243 | ERS3771507 | ERR771000 | ERZ1741337 | ERS667619 |
| OSD63_2014 | ERZ1089244 | ERS3771508 | ERR770984 | ERZ1741229 | ERS667597 |
| OSD69_2014 | ERZ1089245 | ERS3771509 | ERR770981 | ERZ1741348 | ERS667594 |
| OSD70_2014 | ERZ1089246 | ERS3771510 | ERR770979 | ERZ1741289 | ERS667593 |
| OSD99_2014 | ERZ1089247 | ERS3771511 | ERR770958 | ERZ1741300 | ERS667567 |

## Verification

The release inventory covered 8,548,176,522 occurrence rows. The mapped and unresolved ERZ sets are disjoint and together cover all 51,274 distinct assemblies. The run list is the exact set of IDs in the mapping. Only the 761 previously unresolved assemblies and their parents received the additional sample checks.

SHA-256 of the input ERZ inventory was `0b7724d263c8ca9fe71d34e19a647bdc3cd11ea1ba1864faf47d3b0717b23ded`. The original compressed mapping had SHA-256 `5c8c42a45dd3c78fa7384ee799dd26bc688b21e210edfa8e3696b53a45302d3b`. The following SHA-256 values cover the three downloads as stored.

```text
5ae13282c674cce30ebd40b672334e45af3577c44aa42241addd34237d5e6dd1  mgnify-2026_07-sra.tsv.gz
e3af9a0cf258b2a05e87ef7983749f6281b6a51abfc0e69bf2a8fd6ec13a7399  mgnify-2026_07-runs.txt
c00d9df43699365ff10aad4b62bd85c247558c3d43490008983a9769cdf76df5  mgnify-2026_07-unresolved.tsv
```
