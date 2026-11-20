"""Completed-results report for this query, including every final related PNG."""
from pathlib import Path
import csv,collections,datetime,hashlib,io,json,math,re,subprocess,sys,time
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
 fs=load(full/'summary.json');rs=load(rep/'summary.json');fm=load(full/'manifest.json');exp=load(rep/'expanded_clusters.stats.json');score=load(rep/'member_scores/complete.json');recl=load(rep/'mmseqs_id30_cov80/complete.json')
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
 figures=[('Conservation in the 331-protein query-anchored alignment',repo/'alignments/S_fiordicum_EVE_passing331_pairwise/query_columns.conserved.png','The 186 shared query positions. Teal shows consensus frequency among all 331 proteins; grey shows coverage; gold identifies the ten highest consensus counts.'),('Tree of the 331 representative-derived proteins plus the query',repo/'alignments/S_fiordicum_EVE_passing331_pairwise/query_anchored.tree.png','The original representative-derived tree. All 332 tips retained, including identical aligned sequences; query highlighted in red.'),('Union tree with membership columns and visible taxonomy',repo/relative/'query_anchored.tree.png','The final R/D/C/N union. Filled squares mean present and outlined squares absent. R green; D blue; C orange; N purple. Each accession occurs once, with every source membership visible. Label and terminal-branch colors denote verified viral families; a separate family legend explains them.')]
 figure_md='\n\n'.join(f'### Figure {i}. {title}\n\n{caption}\n\n![{title}](../{p.relative_to(repo).as_posix()})' for i,(title,p,caption) in enumerate(figures,1))
 text=f'''---
title: "S. fiordicum EVE: representative and full-database searches"
author: "DeepClust retrieval project"
date: "{date}"
---

## Scope and principal results

This report evaluates searching DeepClust representatives and expanding their clusters versus searching every protein directly, using the same 186-residue `S_fiordicum_EVE` query. The user identifies this query as an RdRp-domain fragment. Functional assignments are not established for every hit by this comparison.

The completed full DeepClust search found **{fmt(ac['full_hits'])} accessions**. Representative search found **42 clusters**, expansion produced **4,816 proteins**, and individual rescoring retained **331 proteins**. The two filtered sets share **{fmt(ac['common'])} accessions**: accession recall relative to the full search is **{recall:.2f}%**. There are **{fmt(ac['false_negatives'])} direct-search hits absent from the representative-derived set** and **{fmt(ac['representative_only'])} representative-derived hits absent from the direct search**.

Additional searches found **{fmt(sizes['C'])} ClusteredNR** and **{fmt(sizes['N'])} full-NR accessions** at E-value strictly below 10. Full NR and full DeepClust share **{fmt(inter['full_nr_common_with_full_deepclust'])} primary accession/version identifiers**. The combined alignment and tree contain **{fmt(inter['union_proteins'])} unique protein identifiers plus the query**.

## Query and search design

```text
>{query.id}
{query_text}
```

The original query is preserved, including its single X residue. SHA-256: `{fm['query_sha256']}`.

| Stage | Method and inclusion rule | Counting unit |
|---|---|---|
| Representative DeepClust search | DIAMOND {fm['diamond_version'].split()[-1]}, ultra-sensitive; E-value 10; 53 database shards | Unique representative accession / selected cluster |
| Cluster expansion | Parquet and cluster index; all members of all 42 selected clusters | 4,816 unique protein accessions |
| Member scoring | Exhaustive DIAMOND `--swipe`, ultra-sensitive; report at 1e20, select E-value <10 using the full DeepClust database size | Best HSP per member; 331 passing proteins |
| Full DeepClust search | Same query and seeded DIAMOND search settings; 896 shards; E-value 10 | Unique hit accession after validated merge |
| ClusteredNR | BLASTP 2.17.0+ remote, database `nr_cluster_seq`; retain E-value <10 | Primary subject accession/version |
| Full NR | BLASTP 2.17.0+ remote, database `nr`; retain E-value <10 | Primary subject accession/version |

DeepClust seeded searches used `--max-target-seqs 0`, `--max-hsps 0`, `--no-ranking`, block size 0.5 and four index chunks. The full database contains **{fmt(fm['full_database_sequences'])} sequence records** and **{fmt(fm['full_database_letters'])} residue symbols**. Member rescoring used that full residue count for E-values. Original representative-search E-values use their representative search space; the same bit score can therefore have a different E-value after member rescoring.

Remote BLAST requested up to 1,000,000 targets, well above the observed counts. No coverage filter was imposed. Searches retain original scores and coordinates, query/subject lengths, and query/subject coverage. Subject coverage for exported NCBI HSPs is calculated from the subject coordinate span divided by full subject length. Native E-values from different database sizes and search engines are not interchangeable.

## Representative versus full DeepClust results

| Metric | Result |
|---|---:|
| Representative hits / selected original clusters | 42 |
| Expanded unique proteins | 4,816 |
| Expanded members passing E-value <10 | 331 |
| Direct full-search accessions | {fmt(ac['full_hits'])} |
| In both filtered sets | {fmt(ac['common'])} |
| Full-search only | {fmt(ac['false_negatives'])} |
| Representative-derived only | {fmt(ac['representative_only'])} |
| Full-search hits outside selected clusters | {fmt(ac['full_hits_outside_selected_clusters'])} |
| Full hits inside expanded clusters but not passing member rescoring | {fmt(ac['full_hits_inside_clusters_but_not_passing_member_score'])} |
| Accession recall: common / direct full hits | {recall:.2f}% |
| Fraction of representative-derived hits recovered by full search | {support:.2f}% |

“Full-only” describes the **database search result**, not a full-length RdRp query: both approaches searched with the same short domain fragment. A full-only accession is found in the direct all-protein search but absent after representative selection, cluster expansion and individual filtering. The direct search is an operational reference, not experimentally established biological truth; these losses are not automatically a count of missed genuine RdRp proteins.

The expected inclusion check is that all 331 individually passing representative-derived proteins should also be recovered by the direct scan. There are **{fmt(ac['representative_only'])} exceptions** in this completed comparison. Any exception in a future run must be investigated as a search/processing discrepancy. Exhaustive member rescoring and seeded full search use different candidate-discovery procedures. Such exceptions are reported separately and are never patched into the full-search output.

### Exact-sequence accounting

The comparison retrieved the full source sequence of every direct hit from its original BLAST volume, validated accession and length, and compared exact sequences without trimming or substituting symbols. This distinguishes accession-level disagreement from identical proteins recorded under different identifiers.

| Exact-sequence metric | Result |
|---|---:|
| Direct-search distinct sequences | {fmt(sq['full_unique_sequences'])} |
| Representative-derived distinct sequences | {fmt(sq['filtered_expansion_unique_sequences'])} |
| Shared sequences | {fmt(sq['common_sequences'])} |
| Direct-search-only sequences | {fmt(sq['false_negative_sequences'])} |
| Representative-derived-only sequences | {fmt(sq['representative_only_sequences'])} |
| Direct-only accessions explained by an identical representative-derived sequence | {fmt(sq['false_negative_accessions_explained_by_identical_passing_sequence'])} |
| Sequence recall relative to direct search | {sq['recall_percent']:.2f}% |

## Interpretation for a short RdRp-domain query

Substantial representative-search loss is biologically plausible here. A cluster representative summarizes a protein cluster, but is not guaranteed to maximize similarity to every short region of every member. A member may retain a locally matching RdRp segment while the corresponding segment in its representative is more divergent, truncated, or otherwise poorly represented. If the representative does not pass the threshold, that cluster is never expanded. Rescoring expanded members can remove weak additions but cannot recover an entirely unselected cluster.

This explanation is consistent with the local nature of the search: the query has only 186 residues, the representative HSPs have median query coverage **{rs['coverage']['query']['median_percent']:.1f}%**, and median subject coverage **{rs['coverage']['subject']['median_percent']:.2f}%**. The illustrated 70-member cluster contains proteins 1,514–2,028 residues long, much longer than the query region.

These observations establish a domain-versus-longer-protein context, **not the exact cause of every missed cluster**. Confirming that mechanism requires retrieving each missed member's cluster representative and comparing their alignments over the same query region. Database membership/version differences, alternate accessions, sequence duplicates and search heuristics must be distinguished from biological divergence. The present report does not attribute all losses to clustering or claim that all E-value <10 hits are authentic RdRp domains.

The threshold is permissive. Weak nonviral hits can be incidental; an organism annotated as a fungus or bacterium also does not establish the evolutionary origin of the matched segment. Candidate viral inserts, associated viruses, misannotation or contamination require separate investigation.

## NCBI NR overlap and taxonomy

| Comparison with full DeepClust | Count |
|---|---:|
| Full NR hits | {fmt(sizes['N'])} |
| Shared with full DeepClust | {fmt(inter['full_nr_common_with_full_deepclust'])} |
| Full NR only relative to DeepClust | {fmt(inter['full_nr_only_vs_deepclust'])} |
| DeepClust only relative to full NR | {fmt(inter['deepclust_only_vs_full_nr'])} |
| ClusteredNR hits | {fmt(sizes['C'])} |
| ClusteredNR shared with full DeepClust | {fmt(inter['clustered_nr_common_with_full_deepclust'])} |

The user notes that DeepClust's source data were collected roughly four years before the current NR search. Release age is a plausible contributor to NR-only hits: newer records, changed versions or historical removals can change overlap. This report has not established the exact acquisition date of the NR component, and does not attribute every NR-only hit to age. Search-hit absence is not proof of absence from the entire DeepClust database; that would require lookup in its complete accession index and sequence comparison when identifiers differ.

All **{shared_validation['comparisons']['full_NR']['shared_accessions']} shared full-NR accessions** and **{shared_validation['comparisons']['ClusteredNR']['shared_accessions']} shared ClusteredNR accessions** were also checked by exact full protein sequence against DeepClust; no sequence conflicts were found. This verifies the equivalence of the observed shared accessions, without implying that every non-shared accession represents a novel sequence.

Deduplication compares exact primary accession/version, removing only DeepClust's `NR_` source prefix. Different versions remain distinct. Identical sequences with different accessions are not collapsed in this NR intersection, and alternate identifiers in a redundant NR defline are not expanded into additional hits. These boundaries are distinct from the exact-sequence audit of the two DeepClust strategies.

“GenBank” is the requested display label for the NCBI search source; it includes RefSeq and PDB records as well as GenBank submissions. An overlapping accession appears once, labelled GenBank, with all its source-membership columns filled. The four sets are **R** representative-derived, **D** direct full DeepClust, **C** ClusteredNR and **N** full NR. Filled squares mean present; outlined squares mean absent. Every observed membership combination is tabulated below.

| R | D | C | N | Proteins |
|---|---|---|---|---:|
{chr(10).join(overlap_rows)}

| NCBI search | Viruses | Bacteria | Eukaryota | Other / artificial sequences |
|---|---:|---:|---:|---:|
{chr(10).join(taxonomy)}

The tree displays each accession and its taxonomy on one line. Labels, terminal branches and row guides are colored by the officially ranked viral family, with a separate family legend. Grey denotes an unassigned or unavailable family or a nonviral record; it does not group these records taxonomically. Internal branches remain neutral. Source-membership square colors are independent of family colors. Viral lineages start at the officially ranked family, using NCBI Taxonomy records; proteins without an assigned family are explicitly labelled. Nonviral labels contain organism name and broad group, such as fungus or bacteria. Full lineages are retained in the accompanying table. Protein names and taxon IDs are omitted from displayed labels. All NCBI sequence segments were checked against retrieved source protein sequences.

## Reclustering and the illustrative long-protein cluster

The 4,816 expanded proteins were reclustered with MMseqs2 at 30% sequence identity and 80% coverage of both proteins, E-value 0.001. All original proteins were assigned exactly once, yielding **{fmt(recl['clusters'])} clusters**, including **{fmt(recl['singletons'])} singletons**. **{fmt(recl['clusters_with_evalue_le_10_members'])} clusters** contain at least one passing member; the other **{fmt(recl['clusters']-recl['clusters_with_evalue_le_10_members'])}** contain none. Cluster membership alone is not evidence of a query match.

The largest new cluster has 70 proteins, of which 38 pass the query threshold. It includes 66 IMG proteins from 51 accession-derived project labels, three NR proteins and one Metaclust protein. Project labels are not verified independent samples. Its separate MAFFT L-INS-i full-length alignment has 71 rows including the query and 2,295 columns. This illustrative alignment is distinct from the query-anchored pairwise alignments used for the principal trees.

## Alignment, conservation and tree methods

The principal alignments use independent pairwise local alignments, **not an MSA algorithm**. The best HSP for each protein is projected onto the original query's 186 positions. Unaligned flanks are omitted; positions outside the HSP are gaps. Insertions relative to the query are lowercase in A3M and are not aligned against insertions from other proteins. The tree uses only the 186 uppercase/gap query-position columns. Original accessions and retained sequence substrings are preserved and verified.

For the 331-protein conservation figure, all proteins contribute equally and the query is excluded. Consensus frequency is the most frequent standard amino-acid count divided by 331, so gaps and unknown residues cannot inflate it. Query position 85 is G in all 331 proteins; position 91 is W in all 329 proteins covering it, with two gaps. These are unweighted observations within a selected related set.

Trees were inferred with FastTree 2.1.4, JTT + CAT20, seed 42. They are unrooted; the rectangular drawing origin is arbitrary. Newick internal labels are SH-like local support, not conventional whole-tree bootstrap proportions. The 331-protein alignment plus query contains 197 distinct aligned strings, but all 332 identifiers remain visible. Short partial alignments and the permissive selection threshold limit evolutionary interpretation. The union tree shows source-membership squares and taxonomy next to each accession.

## Validation and reproducibility

All 42 representative clusters were recovered and every expanded accession was individually scored. The direct search is a validated merge of all 896 shards under one parameter set; no selectively replayed hits were patched into it. Accession and exact-sequence accounting are separate. Every alignment row has 186 match columns and every tree tip is checked against its input identifier exactly once. Source and output fingerprints accompany the results.

Canonical result commit: `{publication['commit']}`. Query fingerprint is given above. Full-search TSV SHA-256: `{fs['sha256']}`. Representative-search TSV SHA-256: `{rs['sha256']}`. Union evidence SHA-256: `{digest(o/'complete.json')}`.

[Result directory]({rootlink}) · [Per-protein source membership]({rootlink}protein_source_membership.tsv) · [NR lineage table]({rootlink}nr_overlap_and_lineage.tsv) · [Evidence and hashes]({rootlink}complete.json) · [Full-cluster example]({github}alignments/S_fiordicum_EVE_cluster_Ga0228688_1000152/README.md)

Sources: [NCBI ClusteredNR documentation](https://blast.ncbi.nlm.nih.gov/doc/blast-news/2023-BLAST-News.html#clusterednr-database-on-blast); [FastTree methods](https://morgannprice.github.io/fasttree/); [Price et al., 2010](https://doi.org/10.1371/journal.pone.0009490). NCBI taxonomy and source sequences were obtained from the linked protein records through EFetch; raw provider records and accession-specific lineage tables are retained with the analysis.

## Figure appendix

All final PNGs associated with this query are included below. In the PDF, tall images are reproduced as consecutive large-format plates with a small overlap at page boundaries to preserve readability. Overlapping image strips do not represent additional protein records. Temporary layout previews are excluded.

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
  image=PILImage.open(path).convert('RGB');w,h=image.size;scale=25*72/w;strip=max(1,int((12*72)/scale));overlap=min(35,strip//20);step=strip-overlap;starts=list(range(0,h,step));starts=[x for x in starts if x==0 or x<h-overlap]
  for part,start in enumerate(starts,1):
   stop=min(h,start+strip);tile=image.crop((0,start,w,stop));plate.setFont('Helvetica-Bold',14);plate.drawString(36,14*72-32,f'Figure {index}. {title} — part {part}/{len(starts)}')
   plate.setFont('Helvetica',9);plate.drawString(36,14*72-49,'R: representative-derived · D: full DeepClust · C: ClusteredNR · N: full NR. Filled = present; outline = absent.' if index==3 else caption[:180])
   dh=(stop-start)*scale;plate.drawImage(ImageReader(tile),36,14*72-65-dh,width=25*72,height=dh)
   plate.setFont('Helvetica',8);plate.setFillColor(HexColor('#53616c'));plate.drawString(36,18,f'Original PNG: {path.name} | pixel rows {start+1}–{stop} of {h} | small overlap between parts');plate.setFillColor(HexColor('#000000'));plate.showPage()
  checks.append({'figure':index,'path':str(path.relative_to(repo)),'sha256':digest(path),'width':w,'height':h,'pdf_plates':len(starts),'first_pixel_row':0,'last_pixel_row':h})
 plate.save();pdf=work/'S_fiordicum_EVE_report.pdf'
 subprocess.run(['/usr/bin/pdfunite',str(work/'narrative.pdf'),str(work/'figure_plates.pdf'),str(pdf)],check=True)
 info=subprocess.check_output(['/usr/bin/pdfinfo',str(pdf)],text=True);assert 'Pages:' in info
 (work/'validation.json').write_text(json.dumps({'status':'complete','all_final_query_pngs_included':len(figures),'figures':checks,'pdf_sha256':digest(pdf),'source_result_commit':publication['commit'],'pdfinfo':info},indent=2)+'\n')
 if subprocess.check_output(['git','status','--porcelain'],cwd=repo,text=True).strip():raise RuntimeError('Report built; publication requires a clean repository')
 import shutil
 shutil.copy2(md,repo/'docs/S_fiordicum_EVE_report.md');shutil.copy2(pdf,repo/'reports/S_fiordicum_EVE_report.pdf');shutil.copy2(work/'validation.json',repo/c['repository_result_path']/'report_validation.json');shutil.copy2(Path(__file__),repo/c['repository_result_path']/'provenance/build_report_once.py')
 shutil.copy2(o/'ncbi_shared_sequence_validation.json',repo/c['repository_result_path']/'ncbi_shared_sequence_validation.json')
 paths=[c['repository_result_path']+'/ncbi_shared_sequence_validation.json','docs/S_fiordicum_EVE_report.md','reports/S_fiordicum_EVE_report.pdf',c['repository_result_path']+'/report_validation.json',c['repository_result_path']+'/provenance/build_report_once.py']
 subprocess.run(['git','add','-f',*paths],cwd=repo,check=True);subprocess.run(['git','diff','--cached','--check'],cwd=repo,check=True);subprocess.run(['git','commit','-m','Report RdRp-domain search comparison with all alignment and tree figures'],cwd=repo,check=True);subprocess.run(['git','push','origin','main'],cwd=repo,check=True)
 (o/'report_publication.json').write_text(json.dumps({'status':'published','pdf_url':github+'reports/S_fiordicum_EVE_report.pdf','markdown_url':github+'docs/S_fiordicum_EVE_report.md','pdf_sha256':digest(pdf),'figures':len(figures)},indent=2)+'\n');print('Report published',github+'reports/S_fiordicum_EVE_report.pdf',flush=True)
 for name in ['narrative.md','narrative.pdf','figure_plates.pdf']:(work/name).unlink()

if __name__=='__main__':main(Path(sys.argv[1]))
