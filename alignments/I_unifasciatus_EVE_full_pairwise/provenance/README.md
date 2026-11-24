# I_unifasciatus_EVE analysis procedures

[Final results](../README.md)

These one-time procedures use the explicit external paths and parameters in
`config.json`. Run in a fresh output directory. They reuse the same methods as
the S_fiordicum analysis; they do not repeat or modify the original searches.
No motif filter is applied. Dependencies: Python with Biopython, requests,
matplotlib and Pillow, plus the configured DIAMOND and FastTree executables.
Large source databases and caches remain outside Git.

| File | Purpose |
|---|---|
| `config.json` | Explicit query, source searches, extraction inputs, output paths, executables, figure title, palette and inference parameters. |
| `extract_deepclust.py` | Retrieve selected full protein sequences from previously verified FASTAs or their original BLAST volumes. Verify exact identifiers, lengths and conflicts. Uses the repository's existing BLAST volume reader. |
| `prepare_metadata.py` | Batch NCBI Protein retrieval; preserve GenPept records, full sequences and taxonomy. Check every retained HSP substring against its full protein. |
| `metadata_remote_nr.json`, `metadata_remote_nr_clustered.json` | Explicit metadata acquisition settings and original search schemas for the two NCBI result sets. |
| `process_once.py` | DIAMOND exhaustive pairwise traceback for the already selected DeepClust proteins; query-anchored A3M and original versus traceback scores. This does not rerun or replace the source search. |
| `taxonomy_once.py` | Fetch official ranked taxonomy, preserve family lineages, verify full-sequence identity for shared accessions, and assemble the full-protein FASTA. |
| `add_clustered_nr.py` | Combine four source memberships, add native NCBI HSP projections, infer FastTree and render the tree with taxonomy, protein names and bit-score bars. |
| `plot_alignment.py` | Display all 87 query columns in tree order, with monospaced residues, consensus shading, highlighted conserved positions and the query row. Lowercase insertions remain in A3M. |

Order: extract DeepClust sequences and retrieve both NCBI metadata sets;
run `process_once.py`, then `taxonomy_once.py`, then `add_clustered_nr.py`,
then `plot_alignment.py --config CONFIG`. All other Python stages take the
configuration JSON as their positional argument; metadata acquisition uses
its corresponding metadata configuration.

The full DeepClust input is the explicitly user-authorized 377-hit amended
result: 375 original hits plus two diagnostic seed-pattern recoveries.
`../search_amendment.json` preserves that distinction. The plotting procedures
perform no further amendments. Scores remain native source-search scores;
DIAMOND traceback scores are retained separately. Output publication, directory
guides and final checksum refresh are separate from analysis execution.

## Second-day nucleotide export

`validate_nucleotide_downloads.py` checks downloaded N-containing NR records against public NCBI and revisits the unmapped NR IDs. `publish_nucleotide_fasta.py` joins validated shared-cache records with the bulk NR and IMG exports, persists recovered relationships, and publishes one full FASTA plus separate mapping and sequence-failure reports. Both use `second_day_nucleotides.config.json` via `--config`. See [the completed-results guide](../nucleotide_retrieval.README.md).
