# Project contract

- Git identity email: `tolstoy@nih.gov`.
- Pass inputs, accessions/run IDs, cache/output paths, executables and credentials
  explicitly. Store configurable runtime defaults and source releases outside code.
- Retrieve full original nucleotide contigs, not only CDS regions. Preserve every
  original BLAST field, protein sequence, duplicate and one-to-many relationship.
- Do not translate nucleotide sequences or validate translations unless the user
  explicitly requests it. Do not assume a genetic code for identifier-based retrieval.
- Use official mappings. Do not silently substitute a newer assembly or infer a
  parent from a homologous sequence. SRC/MERC LOGAN trials are documented candidates.
- The requested search is TBLASTN against full nucleotide contigs. Process only
  the supplied protein IDs. Preserve downloaded project files, provider metadata,
  restoration records, full-contig exports and contig-location data.
- Reuse LOGAN BLAST databases. Stream construction and remove owned temporary
  compressed/decompressed full FASTA only after successful DB validation. Extract
  full matching contigs with `blastdbcmd`.
- Read the relevant source memo before changes; document verified findings and
  source-specific limitations. Historical notes do not override this contract.
- Keep secrets, cookies, token responses, database credentials, live caches and
  large data out of Git. Use the sample configs as templates, not job defaults.
- Run the relevant fixture tests. Do not execute a production download/search as
  a routine test. Check worker identity before signaling a live job.

## User decision rule

The user explicitly instructed: **“Never decide anything without asking. Never guess.”**
Carry out explicit instructions as given. Ask the user before an unspecified
choice, assumption, approach or scope change. Do not describe an assistant's
implementation decision as a user request.
