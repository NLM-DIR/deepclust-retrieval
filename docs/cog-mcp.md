# COG database through MCP

When the read-only `mcp__COG` tools are available, use them to inspect COG
definitions, member proteins and genomes, taxonomic distributions, and
protein-to-COG assignments. Call `get_database_info` and retain the returned
release provenance with each result. The interface observed here provides
COG2024; verify the release in each response rather than assuming it is current.

For an exact family such as COG1061:

1. Call `get_cog` with `cog_id: "COG1061"` for its definition and counts.
2. Call `get_cog_members` with the same ID and a bounded `limit` (200 was
   accepted), starting at `offset: 0`. Continue using `page.next_offset` until
   null. Check that all pages report the same `page.total` and release.
3. Preserve membership rows and their `protein_id`, `gene_tag`, `assembly_id`,
   `genome_name`, `membership_class`, `bitscore`, and `evalue`. For a protein
   list, deduplicate exact protein IDs and retain the full membership table.
4. The membership endpoint returns identifiers and assignment data, not FASTA
   sequences. Retrieve sequences separately from an authoritative protein
   source, in batches, and compare returned exact accession versions with the
   requested list. Report missing sequences and preserve the source and release.

Counts have different meanings: assignment rows represent gene-tag/COG domain
instances, proteins are distinct protein identifiers, and genomes are assemblies.
For example, the observed COG2024 response for COG1061 reported 2,956
assignment rows, 2,940 proteins and 1,468 genomes. Those figures are a
release-specific example, not an assertion about later releases.

The MCP is read-only. Other tools include `get_protein_cog_assignments` for
domain footprints and membership interpretation, `get_cog_taxonomic_distribution`,
`find_genomes`, and `search_cogs`. Follow pagination and record filters; an
empty result applies to the selected release and query, not necessarily to all
published COG data.


## Gene neighborhoods

The COG2024 [gene table](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/COGorg24.gene.tab.gz) contains gene IDs, nucleotide accessions, coordinates, strands, assemblies and protein accessions. The [assignment table](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/cog-24.cog.csv) maps genes and proteins to COGs, and the [definitions table](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/cog-24.def.tab) supplies names. The [release README](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/Readme.COG2024.txt) describes the fields.

`scripts/deepclust/plots/cog_neighborhoods.py` finds every location of the supplied proteins, selects up to five protein-coding genes on either side in the central protein's direction, and assigns each protein the union of its recorded COGs across genomes. It writes a single JSON file. No nucleotide sequence is needed for this display. A missing assignment does not mean the protein has no function; the table describes only its release's recorded COG assignments.

Provide these paths and URL explicitly, then run from the repository root:

```bash
python scripts/deepclust/plots/cog_neighborhoods.py \
  --proteins "$NODES_JSON" --genes "$COG_GENE_TABLE_GZ" \
  --assignments "$COG_ASSIGNMENT_CSV" --definitions-url "$COG_DEFINITIONS_URL" \
  --output "$NEIGHBORHOODS_JSON"
```

The input JSON is an array of entries. Each entry's `source_protein_id` must be an exact protein accession from the gene table. The complete tree workflow also needs `id`, `name`, `organism`, `genome`, `lineage`, and `cog_footprint`; the FASTA identifier must equal `id`. `lineage` is an array of `{ "id": "...", "name": "...", "rank": "..." }` objects. For a full protein, provide its accession as `id` and an empty `cog_footprint`; for domain entries, use distinct IDs and provide the actual footprint. Do not substitute a domain sequence for a full protein without recording that choice.

## Build trees and interactive views

`scripts/deepclust/plots/build_cog_trees_from_sequences.py` accepts protein or domain FASTA, matching node metadata and neighborhood JSON. It runs an all-against-all MMseqs2 search, produces a maximum-score best-hit tree and/or a FastME BIONJ tree, then builds self-contained HTML views. The maximum-score tree uses the mean of both directional bit scores. FastME uses logarithmic score-derived distances for pairs at or above the requested threshold; other distances are shortest sums through retained links. These are similarity-derived views, not proof of ancestry or the original COG construction links.

Set the environment variables below to your chosen inputs, executables, settings and destinations. The MMseqs2 version must support the requested prefilter mode; FastME and Graphviz are needed for their respective tree types. `MAX_SEQS` must be at least the number of input entries. The FASTA and metadata must contain the same unique IDs.

```bash
python scripts/deepclust/plots/build_cog_trees_from_sequences.py \
  --cog-id "$COG_ID" --sequence-kind "$SEQUENCE_KIND" --trees both \
  --fasta "$FASTA" --nodes "$NODES_JSON" --neighborhoods "$NEIGHBORHOODS_JSON" \
  --output-dir "$OUTPUT_DIR" --mmseqs-work "$MMSEQS_WORK_DIR" \
  --mmseqs "$MMSEQS" --fastme "$FASTME" --graphviz "$GRAPHVIZ" \
  --threads "$THREADS" --max-seqs "$MAX_SEQS" --prefilter-mode "$PREFILTER_MODE" \
  --evalue "$EVALUE" --score-min "$SCORE_MIN" --score-max "$SCORE_MAX" \
  --layout-seed "$LAYOUT_SEED" --plan
```

Use `--sequence-kind protein` or `domain`. Select `--trees besthit`, `fastme`, or `both`; omit the unused executable option when building only one tree; the layout seed is needed only for the best-hit tree. `--plan` checks inputs and reports the quadratic matrix size and output locations without writing data. After reviewing the settings and workspace, run the same command with `--run` instead. An incomplete all-against-all result or disconnected score-threshold graph stops the workflow with an error. Output and MMseqs database workspaces are explicitly supplied, separate directories and cannot be under `/tmp` or `/var/tmp`. The workflow retains its output and MMseqs workspace; inspect them before deciding on cleanup. Before starting any operation expected to create thousands of files, obtain the user's approval for its count, size, destination and retention.

To use **existing results** instead of searching sequences again, call `build_cog_besthit_html.py` with the COG ID, sequence kind, metadata, FASTA, edge table, graph SVG, significance matrix, templates, score bounds and neighborhood JSON; call `build_cog_fastme_html.py` with the COG ID, sequence kind, metadata, FASTA, Newick tree, FastME information/log files, template and neighborhood JSON. Both scripts require explicit input and output paths; see `--help` for their full arguments. The existing [COG1061 results](../figures/cog1061/README.md) are a specific example, not default settings for other COGs.

Validation: run `python -m unittest discover -s tests -p 'test_cog_tree_workflow.py'` for matrix, distance, neighborhood and workflow-orchestration checks and `node tests/test_cog_tree_controls.js` for interaction checks on the published COG1061 views. The control test uses a simulated DOM, not a browser. The generalized sequence-to-tree workflow has not yet completed an end-to-end run with FastME; the unit and in-memory checks do not establish that it does.

Sources: [COG web site](https://www.ncbi.nlm.nih.gov/research/cog/),
[COG REST API](https://www.ncbi.nlm.nih.gov/research/cog/api/),
[COG2024 data](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/),
and [COG2024 publication](https://doi.org/10.1093/nar/gkae983).
