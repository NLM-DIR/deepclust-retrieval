# Selected IMG/M scaffold retrieval

User policy: selected full scaffolds only for protein hits. Whole-project IMG
restoration/download workers are stopped and their entrypoints default to
`scaffold_only`. Authentication or mapping failures do not trigger a bulk
fallback. Existing cache entries remain reusable. Whole-project files require a
later explicit user request and the corresponding acquisition-mode opt-in.

`img_scaffold_retrieval.py` retrieves complete scaffold nucleotide records by
official gene identifiers. It supports three modes: `prepare`, `retrieve`, and
`ingest`. Job inputs, cache/output paths and a source snapshot label (`--release`)
are required. Runtime controls live in `runtime_defaults.json`; IMG endpoints and
the documented gene-detail query parameters live in `source_releases.json`.

Every mode preserves all original BLAST columns and supplied amino-acid sequences
in `protein_to_contig.tsv`. Duplicate input rows and one-to-many mappings remain;
`full_contigs.fna` contains one copy of each scoped nucleotide record. `status.json`
reports requested/found proteins, reasons for unresolved rows and full-contig
counts; final counts are also printed. An unresolved retrieval exits with code 3.

## Run on a BLAST result

Supply `--blast`, `--protein-column`, `--cache`, `--output` and `--release`. Use
`--headerless` for standard outfmt 6 or `--fields` for a custom field list.
`--accessions` instead accepts one native/DeepClust protein ID per line.
Expanded cluster tables should normally use `--protein-column member_id`.

Metagenome gene IDs require their exact IMG taxon. Supply `--taxon-id`, a
`--taxon-column`, or `--taxon-map` (TSV columns `project`, `taxon_oid`). The explicit
map may use the original protein accession as its project key for exceptional
individual IDs. Without an override, existing cached project aliases and an
explicitly supplied `--catalogue` GOLD metadata database resolve Ga project IDs.
Conflicting taxa remain unresolved; the program does not select a newer assembly.
Globally unique numeric IMG gene IDs can be imported into Workspace directly and
the HTTP adapter can resolve their taxon from the official Gene Detail page.

The cache is checked before HTTP. Existing complete GFF/FNA project indexes in
`--cache` are also reused; their immutable file-version identity is preserved in
the output rather than relabelled as a new web release. `--nucleotide-version`
optionally pins that existing assembly version. Selected scaffold objects are
separately scoped to the explicit `--release` and taxon.

## Prepare official Workspace batches

Use `--mode prepare --offline`. It makes no HTTP requests. Missing genes that have
usable identifiers go into `workspace_gene_sets/batch_*.tsv`; `workspace_batches.json`
contains paths, gene counts and hashes. The generic batch size is configurable
with `--batch-size`. A Workspace file begins with `gene<TAB>set_name`; metagenome
records are `taxon_oid assembled native_gene_id`, and isolate numeric genes are
listed directly. Missing/ambiguous project mappings remain separately reported.

In authenticated IMG/MER:

1. Import a generated file into **My Data Sets → Gene → Import & Export**.
2. Select the set and use **Genomes & Scaffolds → View Scaffolds**, then save the
   result as a Scaffold Set.
3. Export full scaffold nucleotide FASTA using the Scaffold Set's **Import &
   Export** tab or Scaffold Cart's **Fasta Nucleic Acid File**. Use IMG computation
   jobs for large exports. Export corresponding GFF/mapping information as well.

This is selected scaffold export. **Genome Cart → Download Genomes** is a wrapper
around the file portal and can still require complete file/tape restoration.

## Authenticated HTTP retrieval

Use `--mode retrieve`. The HTML adapter requests the documented Gene Detail page,
requires the table to identify the requested gene, follows explicit scaffold links,
reads the official full scaffold length and follows an explicit DNA/FASTA export
link or ordinary GET/POST form. It never invents scaffold suffixes or an export API.
Unsupported layouts/JavaScript-only export controls are reported for inspection.

`--cookie-file` accepts an existing legitimate IMG session in Netscape cookie-jar
format, with permissions 600. A JGI Data Portal Bearer token does not establish this
session in our tests. Cookies are not written to output, receipts or documentation.
The client follows redirects only within the configured origin, preserves hidden
form fields in memory, throttles requests, and stops further remote attempts for
the batch after an authentication, network, service-limit or external-redirect
failure. It does not bypass browser challenges. An expired cookie jar can be
replaced and the same request rerun with `--resume`.

The adapter requires one exact selected FASTA record whose ID and length match
the selected scaffold. Region controls must start at 1 and end at the official
full length. CDS/protein exports, ambiguous IDs, incomplete sequences and HTML
login pages are rejected. Live support for a provider layout must not be inferred
from fixture tests.

## Import official exports into the cache

Use `--mode ingest`, the same input/cache/output/release arguments, and:

- `--mapping` with normalized **official** columns
  `taxon_oid`, `gene_id`, `scaffold_id`, `length`; or
- `--gff` and `--taxon-id` for one project's official GFF. Full lengths must be
  established by `##sequence-region scaffold 1 LENGTH` or an explicit region/
  scaffold/contig feature covering the full scaffold. The maximum CDS coordinate
  is never used as a substitute for full scaffold length. If an export omits full
  lengths, use the official scaffold table to supply the normalized mapping.

Also supply `--fasta` and `--source-url` identifying the official export. A ready
same-origin IMG export URL can instead be supplied as `--fasta-url`, with browser
cookies if required. Signed URL query values and session fields are not retained
in receipts. Download/transfer the export unchanged; do not use CDS FASTA here.

FASTA IDs must be exact native scaffold IDs or `taxon assembled scaffold_id`.
An unqualified ID shared by several taxa is rejected. All mapping scaffolds must
be present and match their official full lengths before sequence publication.
Official GFF aliases (`ID`, `protein_id`, `locus_tag`, `Name`) are retained. The
import receipt records GFF/mapping and FASTA hashes. Only the nucleotide records
and validated mappings need to remain for later cache-only retrieval.

`--mode retrieve --offline` subsequently uses these objects without authentication.
`--resume` permits re-export after imports while requiring identical original
input/release/lookup settings. Use a new output directory for a different BLAST.

## Persistent cache

Within the explicitly supplied shared cache:

```text
scaffolds/cache.sqlite       release/taxon/gene → scaffold and provenance
scaffolds/objects/<sha256>   immutable canonical full-scaffold FASTA
scaffolds/locks/             gene-fetch and scaffold-publication locks
```

The existing large `cache.sqlite`, project objects and restoration queues are
preserved. Cache reads validate object hashes, nucleotide IDs and full lengths.
Different sequences under the same release/taxon/scaffold identity are rejected.
Concurrent retrievals lock and recheck each gene before requesting it remotely.

## Verification, 6 November 2026

Local HTTP fixtures cover a complete gene → scaffold → POST DNA export → persistent
cache → offline reuse workflow, one-to-many mappings, numeric gene IDs, duplicate
BLAST rows/AA preservation, login/challenge failures, partial/CDS rejection,
taxon conflicts, GFF imports and corrupt/conflicting cache objects.

The live two-protein smoke test reused **one existing full cached contig**. The
uncached Ga0123349 hit returned **browser_auth_required**; one Workspace import
batch was generated. **No new live targeted scaffold download is validated yet.**
The adapter must be checked against the actual authenticated IMG layout when a
usable IMG session is available. This limit is separate from the documented GUI
capability and from the functioning cache/export importer.

## Official documentation

- https://img.jgi.doe.gov/docs/IMGWorkspaceUserGuide.pdf — section 5.2, genes to scaffolds.
- https://img.jgi.doe.gov/docs/Saving%20Sharing%20and%20Analyzing%20User%20Defined%20Bins.pdf — full scaffold nucleotide FASTA and GFF exports.
- https://img.jgi.doe.gov/docs/faq/ — exact cart/Workspace import identifiers.
- https://sites.google.com/lbl.gov/imghelp/home/download — file downloads versus selected sequences.
- https://groups.google.com/a/lbl.gov/g/img-user-forum/c/2ShtYn0s1iQ — official gene-detail URL formats and historical ID remapping.


Full-current-hit preparation completed at 18:33:47 EST: **99,247 uncached genes in
100 Workspace files**, **2,379 proteins / 2,285 full contigs reused from cache**,
and **7,973 proteins needing taxon mapping**. All 109,721 input rows and all 15
original columns, including member_sequence, were checked against the output;
batch identifiers/counts and SHA256 checksums were verified. These batch counts
are prepared identifiers, not newly downloaded scaffolds. Final focused checks:
14 new scaffold tests + 3 existing project-cache tests + 4 configuration tests.


## Chrome session-file import

After logging in, use Chrome DevTools Network -> reload -> main.cgi document ->
Copy -> Copy as cURL. Save the clipboard as a private file with `umask 077` and
`pbpaste > filename`, and transfer it to the server over the established SSH route.
Never execute that copied command or put it in chat. `img_chrome_session.py`
converts it locally using required `--input`, `--output` and `--origin` arguments;
`--replace` explicitly renews an existing session file. It makes no network calls
and records no copied header values in logs. Four tests verify text-only parsing,
private atomic output, same-origin checks and literal shell text remaining inert.
Use the resulting private Netscape jar with `--cookie-file` and the copied CGI
namespace (normally `--base-url https://img.jgi.doe.gov/cgi-bin/mer/main.cgi`).
A copied session is not proof that authenticated server requests or live scaffold
exports work; verify those separately. Clean up the raw request after validation.


## Full-project cache cleanup

On6November2026 the user requested deletion of full assembly bundles. The cleanup
removed310.15GB of full bundles/assemblies/GFF files and their large indexes.
Only2487 selected full scaffolds (7.48MB) and2585 exact gene links remain in the
compact project cache; its index is22.34MB. Project catalogue metadata and hit
outputs are preserved. Retained subsets have new immutable version keys with
original-source provenance in the cleanup manifest. Whole-project file receipts
are marked deleted_by_user. There is no automatic bulk-download fallback.


## Live verification update (2026-11-06)

Authenticated retrieval is now verified. A25-scaffold list yielded25full contigs
(102,031nt), matching retained original-bundle sequences, in45.33seconds.
IMG limits synchronous export to10scaffolds per request; the helper splits longer
lists. The short CLI accepts an ID or @FILE of IDs, an explicit taxon and output.
Use img_download_scaffold.py --help; configuration provides cookie_file, base_url,
sources_file and defaults_file. Earlier unverified-authentication checkpoints above
are historical. See the IMG memo for receipts and known Gene Cart upload stalls.
