# Suggestion: BigQuery access for LOGAN v1.2

It would be useful to get access to NCBI’s SRA data in BigQuery for the LOGAN
v1.2 search.

The idea is to look at runs where we already found hits and find other runs with
similar sample descriptions or taxonomic profiles. We could then search those
runs for related proteins, including runs added in LOGAN v1.2. This would help us
prioritize which assemblies to search; the sequence search would still be needed
to confirm any hits.

To try this, we need an NCBI Google Cloud project where my account can run
BigQuery jobs. The current login can see the STAT table’s schema, but it cannot
create query jobs in the configured project.

[Full analysis plan and access details](logan-v12-candidate-selection.md)
