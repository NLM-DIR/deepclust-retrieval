"""One-time metadata and sequence capture for the full NR search."""
from pathlib import Path
import csv,gzip,hashlib,json,sys,time,urllib.request,urllib.parse,xml.etree.ElementTree as E

def main(config):
 c=json.loads(config.read_text());p=Path(c['output']);deadline=time.time()+c['metadata_wait_seconds']
 if (p/'metadata_complete.json').exists():return
 while not (p/'complete.json').exists():
  if (p/'status.json').exists() and json.loads((p/'status.json').read_text()).get('status')=='failed':raise RuntimeError('Remote NR search failed')
  if time.time()>deadline:raise TimeoutError('Remote NR search not complete')
  time.sleep(c['metadata_poll_seconds'])
 rows=list(csv.DictReader((p/'hits.tsv').open(),fieldnames=c['columns'],delimiter='\t'));rows=[r for r in rows if float(r['evalue'])<c['inclusion_evalue_strictly_less_than']];ids=sorted({r['saccver'] for r in rows});records={};seqs={}
 with gzip.open(p/'protein_records.xml.gz','wt') as raw:
  raw.write('<FetchedProteinRecords>\n')
  for i in range(0,len(ids),c['metadata_batch_size']):
   url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode({'db':'protein','id':','.join(ids[i:i+c['metadata_batch_size']]),'rettype':'gp','retmode':'xml','email':c['email'],'tool':'deepclust_retrieval'})
   for attempt in range(c['metadata_retries']):
    try:
     root=E.fromstring(urllib.request.urlopen(url,timeout=c['metadata_http_timeout']).read());break
    except Exception:
     if attempt+1==c['metadata_retries']:raise
     time.sleep(c['metadata_retry_delay'])
   for seq in root.findall('.//GBSeq'):
    raw.write(E.tostring(seq,encoding='unicode')+'\n');a=seq.findtext('GBSeq_accession-version') or seq.findtext('GBSeq_primary-accession')
    records[a]={'accession':a,'organism':seq.findtext('GBSeq_organism',''),'taxonomy_lineage':seq.findtext('GBSeq_taxonomy','')};seqs[a]=seq.findtext('GBSeq_sequence','').upper()
   print('Metadata:',len(records),'/',len(ids),flush=True);time.sleep(c['metadata_request_delay'])
  raw.write('</FetchedProteinRecords>\n')
 missing=set(ids)-set(records)
 (p/'metadata_missing.json').write_text(json.dumps(sorted(missing))+'\n');assert not missing, 'Missing requested accessions'
 for r in rows:
  s=seqs[r['saccver']];assert len(s)==int(r['slen']),r['saccver'];assert r['sseq'].replace('-','')==s[int(r['sstart'])-1:int(r['send'])],r['saccver']
 with (p/'protein_metadata.tsv').open('w') as h:
  w=csv.DictWriter(h,fieldnames=['accession','organism','taxonomy_lineage'],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records[a] for a in ids)
 with (p/'hit_proteins.faa').open('w') as h:
  for a in ids:h.write('>'+a+'\n'+seqs[a]+'\n')
 validation={'status':'complete','proteins':len(ids),'all_hit_substrings_verified':True,'fasta_sha256':hashlib.sha256((p/'hit_proteins.faa').read_bytes()).hexdigest()}
 (p/'sequence_validation.json').write_text(json.dumps(validation,indent=2)+'\n');(p/'metadata_complete.json').write_text(json.dumps(validation,indent=2)+'\n')
 print('NR metadata and sequences complete',len(ids),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
