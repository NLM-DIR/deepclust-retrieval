import csv,json,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_contig_cache import ContigCache
from scripts.deepclust.providers.img.retrieve_img_batch import run,import_exports,resolve_taxa
from scripts.deepclust.common.nucleotide_common import Unresolved

class BatchTests(unittest.TestCase):
 def test_taxon_lookup_uses_protein_index_and_preserves_ambiguity(self):
  import sqlite3
  with tempfile.TemporaryDirectory() as tmp:
   p=Path(tmp);pc=ProjectCache(p/'projects');m=MappingCache(p/'map.sqlite',10)
   gold=p/'gold.sqlite';db=sqlite3.connect(gold);db.execute('create table analysis_projects(gold_id text primary key,img_taxon_ids text)');db.close()
   for protein,taxon,contig in [('P1','1','a'),('P1','1','b'),('P2','1','a'),('P2','2','b')]:
    m.observe('IMG',protein,protein,taxon,contig,100,'original_scaffold','','verified',{})
   queries=[];m.db.set_trace_callback(queries.append)
   result=resolve_taxa(['P1','P2','P3'],m,pc,gold)
   self.assertEqual(result['P1']['taxon'],'1')
   self.assertEqual(result['P2']['reason'],'taxon_ambiguous')
   self.assertEqual(result['P3']['reason'],'taxon_not_in_official_catalogues')
   query=next(q for q in queries if q.startswith('select taxon from relationships'))
   plan=' '.join(str(tuple(r)) for r in m.db.execute('explain query plan '+query))
   m.close();pc.db.close()
   self.assertIn('relationship_protein',plan);self.assertIn('protein=?',plan)


 def test_import_requires_whole_record_and_exact_digest_and_handles_new_input_sets(self):
  import hashlib
  with tempfile.TemporaryDirectory() as directory:
   p=Path(directory);table=p/'mapping.tsv';fasta=p/'full.fna'
   fields=['member_id','img_status','img_project','img_fasta_record_id','img_contig_id','img_contig_length','img_contig_sha256']
   with table.open('w') as f:
    w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader()
    for name in 'AB':w.writerow(dict(member_id='X_JGI_Ga1_'+name,img_status='found',img_project='IMG_1',img_fasta_record_id='source|'+name,img_contig_id=name,img_contig_length=4,img_contig_sha256=hashlib.sha256(b'ACGT').hexdigest()))
   fasta.write_text('>source|A\nACGT\n>source|B\nACGT\n')
   m=MappingCache(p/'map.sqlite',10);c=ContigCache(p/'dna.sqlite',p/'objects',10)
   spec=dict(table=str(table),fasta=str(fasta),provider='IMG',receipt_directory=str(p/'receipts'))
   import_exports([spec],{'X_JGI_Ga1_A'},m,c,lambda *a,**kw:None,1)
   self.assertEqual(c.get('1','A',4),'ACGT');self.assertIsNone(c.get('1','B',4))
   import_exports([spec],{'X_JGI_Ga1_B'},m,c,lambda *a,**kw:None,1)
   self.assertEqual(c.get('1','B',4),'ACGT')
   fasta.write_text('>source|A\nACGA\n>source|B\nACGT\n')
   with self.assertRaisesRegex(ValueError,'differs from mapping'):
    import_exports([spec],{'X_JGI_Ga1_A'},m,c,lambda *a,**kw:None,1)
   m.close();c.close()

if __name__=='__main__':unittest.main()
