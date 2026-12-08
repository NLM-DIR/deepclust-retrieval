# S_fiordicum_EVE analysis provenance

[Parent: final combined results](../README.md) · [All result directories](../../../docs/S_fiordicum_EVE_results.md)

These are the one-time analysis procedures for the reported query, not generic
provider-retrieval commands. The numbered stages are `process_once.py`, then
`add_clustered_nr.py`, then the two plotting scripts, then `build_report_once.py`.
The analysis/report stages and alignment plot accept an explicit configuration
JSON path; the intersection plot takes explicit input/output paths as described below. No analysis should be rerun in the published directory.

Stages 1 and 2 need the original query, completed search manifests/receipts,
verified full hit proteins, the R flags in the retained membership table, completed NCBI search/sequence/metadata
files and the ranked-family table. Those external inputs are identified by
`config.json` and the result receipt; the repository alone is not a self-contained
copy of the multi-terabyte databases or all run inputs. Dependencies include
Python/Biopython, matplotlib, DIAMOND with BLAST support and FastTree. The report
also needs Pillow, ReportLab and the repository renderer, plus pdfunite/pdfinfo.

Stage 1 exports the DeepClust pairwise alignment only; stage 2 builds the final
R/D/C/N union tree once. The R subset is read from the retained membership table,
so neither deleted result directory is required. This one-time procedure verifies
that all R IDs are in D and stops if that verified condition changes. For a styling-only change use `draw_tree` in
`add_clustered_nr.py` with the existing Newick, memberships, taxonomy and explicit
family palette; there is no reason to rerun a sequence search or tree inference.
The source search output is never patched.

The report builder writes the PDF/Markdown into the configured checkout but does
not commit or push. Review the rendered pages, then publish the scoped changes.
Other scripts write to the configured external output directory. Keep the curated directory READMEs when
publishing regenerated data, and update output hashes afterward.

## Files in this directory

| File or directory | Contents and reason retained |
|---|---|
| [README.md](README.md) | Script order, external prerequisites, publication instructions and this inventory. |
| [rebuild_logan_revalidated.py](rebuild_logan_revalidated.py) | Rebuild the LOGAN extension after current-contig revalidation. It replaces only uniquely matched proteins, keeps unresolved originals, calls the existing master-alignment, motif, tree and plotting procedures, and records replacement decisions. Supply all paths, tools and settings in an external JSON configuration. |
| [finish_logan_revalidation.py](finish_logan_revalidation.py) | Wait for an active revalidation to merge, retry failed proteins using the same search settings and run grouping, then call the existing tree coordinator and publish the resulting files. Runtime paths and task limits are explicit configuration. |
| [process_once.py](process_once.py) | Stage 1: validate/retrieve already selected full DeepClust hit sequences, export exhaustive DIAMOND tracebacks, construct the D-only A3M and receipt. It no longer renders an intermediate tree. |
| [add_clustered_nr.py](add_clustered_nr.py) | Stage 2: union the D/R sets with completed C/N hits, validate sequence substrings, deduplicate exact accessions, infer the combined tree and render current family colors and official protein names. Contains draw_tree for presentation-only updates. |
| [build_report_once.py](build_report_once.py) | Build the completed-results Markdown and PDF from external run evidence and the retained figures. Includes the intersection PNG, full alignment and final tree as consecutive plates; validates and writes its scoped report outputs for review. |
| [plot_alignment.py](plot_alignment.py) | Reorder A3M rows to the displayed Newick tree order without changing headers/residues; render the full monospaced alignment PNG and export per-position conservation counts. Explicit --config supplies paths and fonts. |
| [plot_intersections.py](plot_intersections.py) | Recount the four source sets, verify the exclusive intersections and diagram geometry, and render source_intersections.png. Requires NumPy and matplotlib. |
| [filter_gdnq.py](filter_gdnq.py) | One-time coverage filter for query positions 116–119: gap-free and configured-motif A3Ms, a fresh FastTree inference for each subset, and separate PNGs using the existing renderers. Validates every retained sequence/header and preserves the full-set artifacts. |
| [gdnq_filter.json](gdnq_filter.json) | Explicit motif positions, explicit xD[DN]x regex, expected subset counts, source/output paths, renderer paths and FastTree settings for this filter. |
| [config.json](config.json) | Original external paths, executables, search/alignment settings and family-color palette. Copy and edit for another workspace; it is not a portable default configuration. |
| [clustered_nr_search.json](clustered_nr_search.json) | Exact remote BLAST command, output schema, query fingerprint and database nr_cluster_seq for the completed ClusteredNR search. |
| [full_nr_search.json](full_nr_search.json) | Equivalent command/schema/query provenance for the completed remote full-NR search against nr. |
| [clustered_nr_sequence_validation.json](clustered_nr_sequence_validation.json) | 249 ClusteredNR source-protein and retained-HSP checks, FASTA fingerprint, and PDB accession/chain representation note. |
| [full_nr_sequence_validation.json](full_nr_sequence_validation.json) | 1,051 full-NR source-protein and retained-HSP checks and FASTA fingerprint. |

For `rebuild_logan_revalidated.py`, supply `old_proteins`, `retained_proteins`,
`updated_proteins`, `revalidation_table`, `previous_tree_decisions`,
`base_alignment`, and `base_full_fastas` (a list covering
every base-alignment ID). Supply `stage` on the approved VAST filesystem and
`destination` in the alignment directory, plus `repository`, `plot_data`,
`plot_config`, `alignment_builder`, `plotter`, and the executable paths
`python`, `mmseqs`, `fasttree`, and `diamond`. Set `threads`, `seed`, and
`score_evalue` explicitly. The retained FASTA and previous decisions must already
reflect the protein and full-contig duplicate comparison: the coordinator checks
the retained sequences and recorded exclusion decisions but does not perform that
contig comparison itself. It uses the existing master and motif rule, recalculates LOGAN scores,
and removes its staging directory after success or failure. It refuses to
overwrite existing tree files with uncommitted changes. A result marked
`matched` must have exactly one revalidated ORF; ambiguous and unresolved
accessions retain their original proteins even if the sequence also occurs
elsewhere in the tree; the duplicate relationship is recorded. Results marked
as replacements are recorded in `revalidation_tree_changes.tsv`.

`finish_logan_revalidation.py` accepts an external JSON configuration containing
the original revalidation settings and controller PID, `poll_seconds`, retry
prefix, task and worker limits, `python`, `revalidation_script`,
`tree_coordinator`, `tree_config`, `repository`, `git`, `git_email`, the exact
`git_paths`, and a commit message. Its retry only replaces failed rows with
results produced using the same search parameters; unresolved proteins remain
unresolved. Temporary retry files are removed after the attempt. The tree
coordinator then validates and publishes the rebuild using the existing scripts.

## Intersection figure

`plot_intersections.py` accepts explicit `--membership`, `--summary` and `--output`
paths. It counts unique IDs and every R/D/C/N membership combination, verifies
these against `source_intersections.json`, verifies R is contained in D, and
checks that each plotted label lies in its exact set-membership region. Every
observed region must be represented. Areas are schematic, not proportional.

## Alignment display

Run `plot_alignment.py --config CONFIG.json` after the combined tree exists.
The script checks exact one-to-one tip/sequence membership, applies the same
ladderization as the tree renderer, and verifies that rewriting A3M changes only
row order. Query identity is read from `role=query`, so it need not be the first
row. Consensus counts exclude the query and all nonstandard residues; their
denominator is every non-query protein, including gaps. Top-ten ties are broken
by query position. The PNG hides lowercase insertions while the A3M retains them.

## Protein names on tree labels

`ncbi_protein_names` reads the cached `protein_records.xml.gz` files identified
by the ClusteredNR and full-NR paths in the explicit configuration. It uses the
Protein feature's product annotation, or the record definition when no product
is present. Only an exact trailing organism suffix is removed from a fallback
definition. The full-NR record takes precedence for shared accessions. The raw
definition and annotation source remain in `nr_overlap_and_lineage.tsv`.
`draw_tree` appends the verified name after the lineage, on the same row.

## Hit-strength column

`hit_bit_scores` reads original `bitscore` from `protein_membership_and_scores.tsv`
for D members and `nr_added_alignment_scores.tsv` for NCBI-only additions.
`draw_tree` requires exactly one finite score per non-query tip and a nonzero
range. Bars use one global `(score − min)/(max − min)` scale. The query is fixed
at 1.0 by request. Zero has an endpoint marker on the pale full-scale track.
The completion receipt records the measured range and validates unchanged
Newick, A3M, source scores, memberships and row order after this display change.

## GDNQ subsets

Run `filter_gdnq.py gdnq_filter.json` only with fresh output subdirectories.
It strips lowercase insertions only to locate the 186 query-aligned positions;
filtering uses positions 116–119. Gap-free allows any residue at all four
positions. The motif subset currently uses the configured regex `[^-]D[DN][^-]`
for xD[DN]x, replacing the previous exact-GDNQ rule. It keeps the `gdnq_exact`
directory name to preserve URLs. The full decision table retains exact-GDNQ
flags alongside pattern matches and marks the 106 additions. All columns,
original headers and lowercase insertion residues remain in each retained A3M
row. FastTree is rerun independently on each subset with the original seed/model,
not obtained by pruning the original tree. Each alignment follows its own
new tree order.

`draw_tree` accepts an optional figure title to identify the subset.
`plot_alignment.py` accepts an explicit ordering-tree path, an optional
`alignment_allow_tree_subset` flag, and a filter caption. The default still
requires exact tree/alignment membership. In subset mode every alignment ID
must exist in the ordering tree; filtering its terminal order cannot introduce
or reorder other IDs. Conservation is recalculated for each subset.

## UniParc source follow-up

`publish_upi_once.py` publishes the eight inspected source relationships from
saved provider responses to the permanent metadata/nucleotide caches and the
combined retrieval export. It requires explicit repository, evidence, output,
cache and mapping-configuration paths. It refuses a completed second publication,
checks annotated protein equality or the two explicitly accepted discrepancies,
preserves source nucleotide sequences, and records full-scaffold versus gene-only
context. It is a one-time provenance procedure, not a general patent resolver.
Source URLs, saved responses and completion evidence are referenced in the
consolidated `S_fiordicum_UPI_investigation_20261120` record.


## Combined-days motif analysis

[Combined results and file guide](../combined_days_motif.README.md) use new
`combined_days_motif.*` files in the first-day directory. All previous result
files remain unchanged. New second-day proteins have a separate NEW marker;
R/D/C/N flags come from day one for original/shared proteins and day two for
new proteins. Both queries are explicitly retained.

- `combined_days_build.py`: read both sets, verify shared complete sequences,
  align every protein and query two against query one with one uniform DIAMOND
  command, apply the motif after alignment, and infer a new FastTree.
- `combined_days_plot_tree.py`: render the new tree with separate NEW/source
  columns, both query highlights, family colors and first-query score bars; then
  append the alignment as the last column of the same PNG.
- `combined_days_plot_alignment.py`: append all first-query columns at exactly
  the tree tip row centers, preserve query highlights, and calculate conservation
  excluding both queries. Existing tree pixels are preserved. The output replaces
  the tree PNG; no separate alignment PNG is generated.
- `combined_days_motif.config.json`: explicit input/output paths, first/second
  query paths, executable settings, motif positions, palette and font paths.

The build and tree renderer take the configuration as a positional argument;
the alignment renderer takes `--config CONFIG --directory RESULT_DIRECTORY`.
The tree renderer invokes it automatically. It can also extend an existing
plain tree PNG; rerunning replaces the alignment panel rather than appending
a duplicate panel. Run the build only in a fresh
external output directory. The plot metadata file records exactly the inputs
needed by the tree renderer; the build generates it in the configured output.
The retained final complete receipt documents the original command comparison,
full-sequence/subsequence checks and exact filtering scope. No alignment is
stopped at the motif: positions 116–119 are consulted only after traceback.
All targets use the same DIAMOND settings, including original full-database
E-value scaling. The historical mix of native BLAST/DIAMOND projections is not
reused in this new uniform analysis. The comparison to the earlier motif subset
is documented in the result guide.

## FastTree parameter check

`fasttree_parameter_check.py` and `fasttree_parameter_check.config.json` preserve
the one-time four-variant experiment on the unchanged combined-day alignment.
The script restores the original input order, runs the approved options, checks
exact tip membership, and compares unrooted edge sides for the specified groups.
Completed results and all output files are described in
[../fasttree_parameters/README.md](../fasttree_parameters/README.md).

## First-day rerun and per-day mapping tables

`first_day_motif_build.py` with `first_day_motif.config.json` selects first-day
members from the uniform cached projections and reruns baseline FastTree.
The existing plotters support its single query and join the alignment to the
tree at identical row centers. See [the result guide](../first_day_motif.README.md).

`export_day_contig_tables.py` with `export_day_contig_tables.config.json` exports
both full E-value ≤10 hit sets, their three-column contig tables, mapping notes
and matching full protein FASTAs. All paths/settings are external. It validates
saved search scores, exact accession/version joins, sequence equality and record
lengths. See [the table guide](../protein_contigs.README.md).

`publish_smags_once.py` incorporates the four exact SMAGs GFF/FASTA recoveries into the first-day nucleotide export, verifies sequence hashes, preserves previous records and refreshes unresolved IDs and counts. Inputs and destinations are explicit command-line arguments.

`publish_metaclust_projects.py --config export_day_contig_tables.config.json --followup RETRIEVAL_DIRECTORY`
merges the completed Metaclust retrieval into both days' nucleotide FASTAs and
mapping exports, validates the new source records and refreshes unresolved IDs
and counts. It preserves the original protein IDs and nucleotide records.
Run `export_day_contig_tables.py` afterward to validate unchanged protein FASTAs
and refresh the published descending-length tables and mapping notes.

`metaclust_similarity_experiment.py --config CONFIG` is the one-time Dee2metaT_5
similarity check. Its external configuration specifies the 78-aa input FASTA,
source-file URL/size/MD5, private token path, DIAMOND executable, threads,
sensitivity, cutoff, output fields and VAST scratch/output directory. The source
protein FASTA is streamed to DIAMOND stdin; the reference contains only the
supplied protein. `metaclust_similarity_hits.tsv` contains all 25 hits, sorted
by bit score, including full matched protein sequences and both coverages.
These are diagnostic similarities, not accepted original-scaffold mappings.
