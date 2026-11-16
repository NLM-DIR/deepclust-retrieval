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

 def test_both_caches_failures_duplicates_and_every_input_accounted_for(self):
  with tempfile.TemporaryDirectory() as tmp:
   p=Path(tmp);pc=ProjectCache(p/'projects');pc.project('Ga1','1')
   source=p/'source.fna';source.write_text('>sB\nACGT\n')
   version,_,_=pc.fetch('IMG_1','fixture',source.as_uri(),'source.fna','nucleotide')
   pc.db.execute('insert into sequences values (?,?,?,?,?,?)',('IMG_1',version,'sB',0,source.stat().st_size,4));pc.db.commit();pc.db.close()
   import sqlite3
   gold=p/'gold.sqlite';db=sqlite3.connect(gold);db.execute('create table analysis_projects(gold_id text,img_taxon_ids text)');db.close()
   m=MappingCache(p/'map.sqlite',10)
   for name in 'ABC':
    with m.db:m._record('IMG','X_JGI_Ga1_'+name,'Ga1_'+name,'1','s'+name,4,'original_scaffold','','verified',{})
   m.close();c=ContigCache(p/'dna.sqlite',p/'objects',10);c.put('1','sA',4,'TTTT','fixture');c.close()
   inp=p/'input.tsv';inp.write_text('protein\tnote\nX_JGI_Ga1_A\tfirst\nX_JGI_Ga1_A\tduplicate\nX_JGI_Ga1_B\tproject\nX_JGI_Ga1_C\tfailed\nX_JGI_Ga99_D\tunmapped\n')
   cfg=dict(input=str(inp),output=str(p/'out'),protein_column='protein',mapping_cache=str(p/'map.sqlite'),sequence_database=str(p/'dna.sqlite'),sequence_objects=str(p/'objects'),project_cache=str(p/'projects'),catalogue=str(gold),cache_timeout_seconds=10,metadata_directory=str(p/'metadata'),prior_exports=[],retry_unresolved=False,progress_interval=1,export_batch_size=10,download_workers=3,top_scaffolds=10,mapping=dict(source_settings=str(Path(__file__).resolve().parents[1]/'scripts/deepclust/source_releases.json'),mapping_batch_size=50,mapping_workers=3),download={})
   with patch('scripts.deepclust.providers.img.retrieve_img_batch.fetch_isolated',side_effect=Unresolved('provider_unavailable','fixture')), patch('scripts.deepclust.providers.img.retrieve_img_batch.discover_taxa',return_value={'X_JGI_Ga99_D':set()}):
    run(cfg)
   summary=json.loads((p/'out/completion.json').read_text());self.assertEqual(summary['requested_proteins'],4);self.assertEqual(summary['recovered_proteins'],2);self.assertEqual(summary['unresolved_proteins'],2)
   with (p/'out/protein_to_contig.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
   self.assertEqual(len(rows),5);self.assertEqual([r['note'] for r in rows],['first','duplicate','project','failed','unmapped']);self.assertEqual(rows[3]['retrieval_reason'],'provider_unavailable')
   self.assertEqual((p/'out/full_contigs.fna').read_text(),'>1|sA\nTTTT\n>1|sB\nACGT\n')
   with self.assertRaisesRegex(ValueError,'same inputs'):
    run(dict(cfg,top_scaffolds=2))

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
