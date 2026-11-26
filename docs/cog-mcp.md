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

Sources: [COG web site](https://www.ncbi.nlm.nih.gov/research/cog/),
[COG REST API](https://www.ncbi.nlm.nih.gov/research/cog/api/),
[COG2024 data](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/),
and [COG2024 publication](https://doi.org/10.1093/nar/gkae983).
