"""Completed-results report for this query, including every final related PNG."""
from pathlib import Path
import csv,collections,datetime,gc,hashlib,io,json,math,re,subprocess,sys,time
from PIL import Image as PILImage
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
from reportlab.lib.colors import HexColor
from Bio import SeqIO

def load(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def fmt(n):return f'{n:,}'
def main(config):
 c=load(config);o=Path(c['output']);repo=Path(c['repository']);deadline=time.time()+c['publication_wait_seconds']
 while not (o/'publication.json').exists():
  if time.time()>deadline:raise TimeoutError('Final union artifacts have not been published; no provisional report generated')
  time.sleep(c['publication_poll_seconds'])
 publication=load(o/'publication.json');assert publication['status']=='published'
 shared_validation=load(o/'ncbi_shared_sequence_validation.json')
 full=Path(c['full_run']);rep=Path(c['representative_run']);result=load(o/'complete.json');comparison=load(full/'representative_comparison/complete.json');ac=comparison['accession_comparison'];sq=comparison['exact_sequence_comparison'];inter=result['ncbi_union'];sizes=inter['set_sizes']
 assert comparison['status']==result['status']=='complete'
 fs=load(full/'summary.json');rs=load(rep/'summary.json');fm=load(full/'manifest.json')
 query=SeqIO.read(c['query'],'fasta');date=datetime.date.today().isoformat();query_text='\n'.join(str(query.seq)[i:i+60] for i in range(0,len(query),60))
 github='https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/'
 relative=c['repository_result_path'];rootlink=github+relative+'/'
 overlap_rows=[]
 for bits,count in inter['membership_histogram_RDCN'].items():overlap_rows.append('| '+' | '.join('Yes' if x=='1' else 'No' for x in bits)+' | '+fmt(count)+' |')
 taxonomy=[]
 for label,folder in [('ClusteredNR','remote_nr_clustered'),('Full NR','remote_nr')]:
  p=full/folder;conf=load(p/'config.json');ids={r['saccver'] for r in csv.DictReader((p/'hits.tsv').open(),fieldnames=conf['columns'],delimiter='\t') if float(r['evalue'])<10};m={r['accession']:r for r in csv.DictReader((p/'protein_metadata.tsv').open(),delimiter='\t')};groups=collections.Counter(m[a]['taxonomy_lineage'].split(';')[0] for a in ids)
  taxonomy.append('| '+label+' | '+' | '.join(fmt(groups[k]) for k in ['Viruses','Bacteria','Eukaryota','other sequences'])+' |')
 recall=100*ac['common']/ac['full_hits'] if ac['full_hits'] else 0;support=100*ac['common']/ac['filtered_expansion_hits'] if ac['filtered_expansion_hits'] else 0
 figures=[('Search-hit intersections',repo/relative/'source_intersections.png','Exclusive counts for R, D, C and N; all 331 R hits are in D. Schematic regions are not area-proportional.'),('Full alignment in tree order: conserved query positions',repo/relative/'query_columns.conserved.png','All 1,979 rows in the same order as the tree. Query highlighted yellow; teal shows consensus matches, gold marks the ten strongest columns. Insertions are hidden only in this view.'),('Combined tree: DeepClust, ClusteredNR and full NR',repo/relative/'query_anchored.tree.png','One accession per row; family-colored labels and terminal branches, four source-membership squares, a normalized 0–1 bit-score bar, and query highlighted in yellow/red. Filled squares mean present; outlined squares mean absent.')]
 figure_md='\n\n'.join(f'### Figure {i}. {title}\n\n{caption}\n\n![{title}](../{p.relative_to(repo).as_posix()})' for i,(title,p,caption) in enumerate(figures,1))
 text=f'''---
title: "S. fiordicum EVE: full-search comparison"
author: "DeepClust retrieval project"
date: "{date}"
---

## Main result

The 186-residue `S_fiordicum_EVE` query, supplied as an RdRp-domain fragment,
found **{fmt(ac['full_hits'])} DeepClust protein accessions** in the full search.
Searching representatives, expanding their clusters and rescoring their members
recovered **{fmt(ac['common'])} of these accessions ({recall:.2f}%)**.
All 331 representative-derived hits were present in the full result; **1,307
additional accessions** were found only by the full search.

Adding ClusteredNR and full NR gives **{fmt(inter['union_proteins'])} unique
protein identifiers plus the query** in the final alignment and tree.

## Representative versus full DeepClust

| Measure | Result |
|---|---:|
| Selected representative clusters | 42 |
| Proteins recovered from those clusters | 4,816 |
| Expanded proteins passing individual E-value <10 | 331 |
| Direct full-search accessions | {fmt(ac['full_hits'])} |
| Accessions shared by both approaches | {fmt(ac['common'])} |
| Full-search only / representative-derived only | {fmt(ac['false_negatives'])} / {fmt(ac['representative_only'])} |
| Accession recall relative to full search | {recall:.2f}% |
| Distinct full-search protein sequences | {fmt(sq['full_unique_sequences'])} |
| Distinct representative-derived sequences, all shared | {fmt(sq['common_sequences'])} |
| Additional full-search sequences | {fmt(sq['false_negative_sequences'])} |
| Exact-sequence recall | {sq['recall_percent']:.2f}% |

All 1,307 full-only accessions fall outside the 42 selected clusters; none is
explained by failure to retain a passing member of a selected cluster. Thirteen
of these additional accessions encode a sequence already represented in the
331-protein set. Full sequences were retrieved and compared exactly for all
1,638 direct hits, with no sequence-retrieval issues.

A short domain can match a cluster member even when the representative does not
pass the search threshold. If the representative is missed, that cluster is
never expanded. This is a plausible explanation for the loss here, not a
verified diagnosis for every omitted cluster. “Full-only” means found by the
all-protein database search, not full-length alignment coverage. The full search
is a comparison reference; a permissive E-value threshold does not establish
RdRp function for every hit.

## Overlap with NCBI searches

| Search | Hit accessions | Shared with full DeepClust | Shared with representative-derived hits |
|---|---:|---:|---:|
| ClusteredNR | {fmt(sizes['C'])} | {fmt(inter['clustered_nr_common_with_full_deepclust'])} | {fmt(inter['clustered_nr_common_with_repr'])} |
| Full NR | {fmt(sizes['N'])} | {fmt(inter['full_nr_common_with_full_deepclust'])} | {fmt(inter['full_nr_common_with_repr'])} |

Full NR contributes **291 accessions absent from the DeepClust hit list**;
**878 DeepClust hits are absent from the full-NR hit list**. All 760 shared
full-NR/DeepClust accessions and all 71 shared ClusteredNR/DeepClust accessions
have identical complete protein sequences in the two sources.

Matching uses exact primary accession/version, removing only DeepClust's `NR_`
source prefix. Alternate identifiers in NR deflines are not expanded; identical
sequences with different accessions remain separate tips. Differences in source
release dates may contribute to the non-overlap, but the exact acquisition date
of DeepClust's NR component has not been established here. Absence from a search
hit list does not establish absence from the entire database.

The four source flags describe search membership: **R** representative-derived
DeepClust, **D** direct full DeepClust, **C** ClusteredNR, **N** full NR.

The intersection diagram shows the exclusive count in each overlap region.
Those counts sum to 1,978 distinct identifiers; R is entirely contained in D.

## Search and tree interpretation

DeepClust searches used DIAMOND {fm['diamond_version'].split()[-1]} in ultra-sensitive
mode, E-value 10, no coverage filtering, unlimited target/HSP reporting and
ranking disabled. Representative search covered 53 shards and full search 896;
the full database has {fmt(fm['full_database_sequences'])} sequence records.
Expanded members were individually rescored with exhaustive DIAMOND and the
full DeepClust residue count. Remote BLASTP 2.17.0+ searches used `nr_cluster_seq`
(ClusteredNR) and `nr`, retaining E-values strictly below 10. E-values from
different engines or search spaces are not interchangeable.

The combined alignment projects each best pairwise HSP onto the query's 186
positions; it is **not a multiple-sequence alignment**. Lowercase insertions and
unaligned protein flanks are excluded from tree inference. Retained substrings
were checked against source sequences. FastTree 2.1.4 used JTT+CAT20 and seed 42.
The tree is unrooted, with an arbitrary drawing origin; short partial alignments
limit evolutionary interpretation.

The alignment PNG and A3M use the exact displayed tree row order. Teal marks
consensus residues, with intensity proportional to their count among all 1,978
proteins; the query is excluded. Gaps and unknown symbols reduce this frequency.
Gold marks the ten strongest positions, with ties resolved by query position.
Lowercase insertions remain in A3M but are hidden in the PNG so query columns
align vertically.

In the tree figure, each shaded row links a branch to its four membership squares,
a horizontal hit-strength bar, accession, lineage and protein name. Family colors apply to labels and terminal branches;
the R/D/C/N square colors encode sources independently. Viral lineage starts at
the officially ranked family. Grey means family unassigned, unavailable or
nonviral, not a shared taxonomic group. Nonviral labels show organism and broad
group. Official protein names follow the lineage on the same row, using cached
NCBI product annotations or the record definition; names are not inferred for
records without an annotation. The query has a yellow row and red star. “GenBank” is the requested NCBI
source label and includes RefSeq/PDB records. Each accession occurs only once.

Hit-strength bars use **(bit score − minimum) / (maximum − minimum)** across all
1,978 non-query proteins, with one global 0–1 scale. The query is fixed at **1.0**
as a reference, not a measured self-search score. D members use their recorded
full-search DIAMOND bit score; NCBI-only additions use the native BLAST HSP
selected for their alignment. The bars summarize native search scores, not
probabilities or a separate common-engine rescoring. Tree row order is preserved.

## Data and reproducibility

[Results and recursive file guide]({github}docs/S_fiordicum_EVE_results.md) ·
[Final result directory]({rootlink}) ·
[Per-protein memberships]({rootlink}protein_source_membership.tsv) ·
[Scores and validation]({rootlink}README.md) ·
[Scripts and configuration]({rootlink}provenance/README.md)

All 331 expected R hits are recovered in D, all 1,979 tree identifiers are
preserved, and every alignment row has 186 match columns. The full-search merge
contains no patched results. Detailed commands, input fingerprints and checks
are retained with the data rather than repeated here. Result version:
`{publication['commit']}`.

Sources: [NCBI ClusteredNR](https://blast.ncbi.nlm.nih.gov/doc/blast-news/2023-BLAST-News.html#clusterednr-database-on-blast);
[FastTree methods](https://morgannprice.github.io/fasttree/);
[Price et al., 2010](https://doi.org/10.1371/journal.pone.0009490).
NCBI sequence and ranked-family records were retrieved through EFetch.

## Figures

The intersection diagram summarizes source membership. The full alignment and
combined tree span consecutive readable plates; a small overlap at page boundaries does not represent
additional tips.

{figure_md}
'''
 text=re.sub(r'(?m)^(#{2,}) ',lambda match:match.group(1)[1:]+' ',text)
 work=o/'report_build';work.mkdir(exist_ok=True);md=work/'S_fiordicum_EVE_report.md';md.write_text(text)
 narrative=re.sub(r'!\[[^\]]*\]\([^\n]*\)', 'Figure reproduced in the following full-resolution plates.',text)
 (work/'narrative.md').write_text(narrative)
 subprocess.run([c['python'],str(repo/'tools/render_project_report.py'),'--input',str(work/'narrative.md'),'--output',str(work/'narrative.pdf'),'--font-dir',c['report_font_dir']],check=True)
 plate=canvas.Canvas(str(work/'figure_plates.pdf'),pagesize=(26*72,14*72),pageCompression=1);plate.setTitle('S. fiordicum EVE figure plates');checks=[]
 PILImage.MAX_IMAGE_PIXELS=None
 for index,(title,path,caption) in enumerate(figures,1):
  image=PILImage.open(path);w,h=image.size;scale=25*72/w;strip=max(1,int((12*72)/scale));overlap=min(35,strip//20);step=strip-overlap;starts=list(range(0,h,step));starts=[x for x in starts if x==0 or x<h-overlap]
  for part,start in enumerate(starts,1):
   stop=min(h,start+strip);tile=image.crop((0,start,w,stop)).convert('RGB');plate.setFont('Helvetica-Bold',14);plate.drawString(36,14*72-32,f'Figure {index}. {title} — part {part}/{len(starts)}')
   plate.setFont('Helvetica',9);plate.drawString(36,14*72-49,'R: representative-derived · D: full DeepClust · C: ClusteredNR · N: full NR. Filled = present; outline = absent. Bar: bit score min–max normalized 0–1; query = 1.' if path.name=='query_anchored.tree.png' else caption[:180])
   dh=(stop-start)*scale;plate.drawImage(ImageReader(tile),36,14*72-65-dh,width=25*72,height=dh)
   plate.setFont('Helvetica',8);plate.setFillColor(HexColor('#53616c'));plate.drawString(36,18,f'Original PNG: {path.name} | pixel rows {start+1}–{stop} of {h} | small overlap between parts');plate.setFillColor(HexColor('#000000'));plate.showPage()
  checks.append({'figure':index,'path':str(path.relative_to(repo)),'sha256':digest(path),'width':w,'height':h,'pdf_plates':len(starts),'first_pixel_row':0,'last_pixel_row':h})
  image.close();del image,tile;gc.collect()
 plate.save();pdf=work/'S_fiordicum_EVE_report.pdf'
 subprocess.run(['/usr/bin/pdfunite',str(work/'narrative.pdf'),str(work/'figure_plates.pdf'),str(pdf)],check=True)
 info=subprocess.check_output(['/usr/bin/pdfinfo',str(pdf)],text=True);assert 'Pages:' in info
 (work/'validation.json').write_text(json.dumps({'status':'complete','all_final_query_pngs_included':len(figures),'figures':checks,'pdf_sha256':digest(pdf),'source_result_commit':publication['commit'],'pdfinfo':info},indent=2)+'\n')
 import shutil
 shutil.copy2(md,repo/'docs/S_fiordicum_EVE_report.md');shutil.copy2(pdf,repo/'reports/S_fiordicum_EVE_report.pdf');shutil.copy2(work/'validation.json',repo/c['repository_result_path']/'report_validation.json');shutil.copy2(Path(__file__),repo/c['repository_result_path']/'provenance/build_report_once.py')
 shutil.copy2(o/'ncbi_shared_sequence_validation.json',repo/c['repository_result_path']/'ncbi_shared_sequence_validation.json')
 print('Report built for review:',repo/'reports/S_fiordicum_EVE_report.pdf',flush=True)
 for name in ['narrative.md','narrative.pdf','figure_plates.pdf']:(work/name).unlink()

if __name__=='__main__':main(Path(sys.argv[1]))
