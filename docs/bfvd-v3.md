# BFVD v3 analysis

IQ is retired. The current protein-to-nucleotide mapper resolves protein
accessions to GIs in ID, requests links from GLink, and resolves nucleotide
GIs back to accessions in ID. The new route requires end-to-end validation.

The full project plan, including GenBank nucleotide mapping and the planned
ICTV exemplar-genome coverage analysis, is in the [BFVD–ICTV coverage plan](../reports/bfvd-v3-ictv-coverage-plan.pdf).

The BFVD v3 release, cluster retrieval, A20 hashes and detailed source-mapping
procedure are documented in the [BFVD v3 analysis reference](../skills/deepclust-retrieval/references/projects/bfvd-v3.md).

BFVD modeled sequences can omit `X` residues present in their original
UniProt proteins. Hashing a modeled sequence alone can therefore miss a known
GenBank protein. Use the full source sequence for an exact SHA-256 lookup,
and retain UniProt's INSDC cross-references as a distinct mapping method.
Inactive UniProt entries can have archived INSDC accessions in UniSave; this
does not by itself establish whether the source accession is currently active.

For mapped protein accessions, public NCBI IPG reports nucleotide accessions
and can group identical proteins. Preserve the relationship from every BFVD
accession to each mapped protein and IPG group. Retrieve each group once and
retain all its reported nucleotide accessions; do not assume equal BFVD modeled
sequences necessarily represent identical full source sequences.

When internal NCBI ID2 access is available, the `coded_by` field in a GenPept
protein record provides its source nucleotide accession without downloading a
nucleotide sequence. This source link and an IPG group's full occurrence list
have different coverage; preserve the method in the result.

Reference: Kim RS et al., *BFVD v3—the atlas of predicted viral protein
structures*, **Nucleic Acids Research**, published 23 November 2026,
[doi:10.1093/nar/gkag1206](https://doi.org/10.1093/nar/gkag1206).
