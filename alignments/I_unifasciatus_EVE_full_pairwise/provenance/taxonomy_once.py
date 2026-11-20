"""Fetch official ranked families for this union; validate shared full proteins."""
import json,gzip,csv,sys,time,hashlib,requests
import xml.etree.ElementTree as E
from pathlib import Path
from Bio import SeqIO
c=json.loads(Path(sys.argv[1]).read_text());o=Path(c['output']);records={};seqs={};taxids={};metadata={}
for key in ['clustered_nr','full_nr']:
 p=Path(c[key])
 for a in SeqIO.parse(p/'hit_proteins.faa','fasta'):
  if a.id in seqs:assert seqs[a.id]==str(a.seq)
  seqs[a.id]=str(a.seq)
 with gzip.open(p/'protein_records.xml.gz','rb') as f:
  for rec in E.parse(f).getroot():records[rec.findtext('GBSeq_accession-version')]=rec
 with (p/'protein_metadata.tsv').open() as f:metadata.update({x['accession']:x for x in csv.DictReader(f,delimiter='\t')})
for a,rec in records.items():
 ids=[q.findtext('GBQualifier_value')[6:] for q in rec.findall('.//GBQualifier') if q.findtext('GBQualifier_name')=='db_xref' and q.findtext('GBQualifier_value','').startswith('taxon:')]
 assert len(set(ids))==1,(a,ids);taxids[a]=ids[0]
ids=sorted(set(taxids.values()));tax={};session=requests.Session()
with gzip.open(o/'taxonomy_records.xml.gz','wt') as raw:
 raw.write('<TaxaSet>\n')
 for start in range(0,len(ids),100):
  params={'db':'taxonomy','id':','.join(ids[start:start+100]),'retmode':'xml','email':c['contact_email'],'tool':'deepclust_retrieval'}
  for attempt in range(3):
   try:
    r=session.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params=params,timeout=90);r.raise_for_status();root=E.fromstring(r.content);break
   except Exception:
    if attempt==2:raise
    time.sleep(3)
  for t in root.findall('Taxon'):
   raw.write(E.tostring(t,encoding='unicode')+'\n');tax[t.findtext('TaxId')]=t
  print('taxonomy',len(tax),'/',len(ids),flush=True);time.sleep(.4)
 raw.write('</TaxaSet>')
assert set(ids)<=set(tax)
rows=[]
for a in sorted(records):
 if not metadata[a]['taxonomy_lineage'].startswith('Viruses'):continue
 t=tax[taxids[a]];lineage=list(t.findall('./LineageEx/Taxon'))+[t];ranked=[i for i,x in enumerate(lineage) if x.findtext('Rank')=='family']
 if ranked:
  ix=ranked[0];family=lineage[ix].findtext('ScientificName');label='; '.join(x.findtext('ScientificName') for x in lineage[ix:])
 else:family='';label='Family unassigned; '+t.findtext('ScientificName')
 rows.append(dict(accession=a,family=family,family_lineage=label))
with (o/'ncbi_family_lineages.tsv').open('w') as h:
 w=csv.DictWriter(h,['accession','family','family_lineage'],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
D={r.id:str(r.seq) for r in SeqIO.parse(c['full_proteins'],'fasta')};shared=[]
for a,s in seqs.items():
 if 'NR_'+a in D:assert D['NR_'+a]==s,a;shared.append(a)
union=dict(D)
for a,s in seqs.items():
 key='NR_'+a if 'NR_'+a in D else 'GenBank_'+a;union[key]=s
assert len(union)==c['expected_union_proteins']
with (o/'full_proteins.faa').open('w') as h:
 for a,s in sorted(union.items()):h.write('>'+a+'\n'+s+'\n')
(o/'ncbi_shared_sequence_validation.json').write_text(json.dumps(dict(status='complete',shared_accessions=len(shared),all_exact=True,union_proteins=len(union),full_fasta_sha256=hashlib.sha256((o/'full_proteins.faa').read_bytes()).hexdigest()),indent=2))
# Extend the existing family palette only for newly observed official families.
import matplotlib.colors as colors
families=sorted({x['family'] for x in rows if x['family']});palette=c['family_colors']
for i,f in enumerate([f for f in families if f not in palette]):palette[f]=colors.to_hex(colors.hsv_to_rgb(((i*.618034+.12)%1,.7,.65)))
c['family_colors']={f:palette[f] for f in families};Path(sys.argv[1]).write_text(json.dumps(c,indent=2)+'\n')
print('families',families,'shared',len(shared),'union',len(union),flush=True)
