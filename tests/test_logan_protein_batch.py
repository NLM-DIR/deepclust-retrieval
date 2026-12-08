import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import shutil
from contextlib import closing
import sqlite3
import subprocess
import sys
import tempfile
import unittest

REPO=Path(__file__).resolve().parents[1]
from blast_fixture import install_taxonomy_fixture
spec=importlib.util.spec_from_file_location('logan_batch',REPO/'scripts/deepclust/providers/logan/search_logan_proteins.py')
batch=importlib.util.module_from_spec(spec);spec.loader.exec_module(batch)


@unittest.skipUnless(all(shutil.which(x) for x in ['zstd','makeblastdb','blastdbcmd','blastdbcheck','tblastn']), 'BLAST tools required')
class LoganBatchTests(unittest.TestCase):
    def setUp(self):install_taxonomy_fixture(self)

    def fixture(self,root,failed=False):
        rng=random.Random(31)
        codons=dict(zip('ACDEFGHIKLMNPQRSTVWY',['GCT','TGT','GAT','GAA','TTT','GGT','CAT','ATT','AAA','CTG','ATG','AAT','CCT','CAA','CGT','TCT','ACT','GTT','TGG','TAT']))
        aa='M'+''.join(rng.choice(list(codons)) for _ in range(119))
        dna='ACGTACGTACGT'+''.join(codons[a] for a in aa)+'TAACCGGTT'
        original=root/'source.fna';original.write_text('>ERR00001_7\n'+dna+'\n')
        compressed=root/'source.zst';subprocess.run(['zstd','-q',str(original),'-o',str(compressed)],check=True)
        table=root/'proteins.tsv';table.write_text('protein_id\tsequence\nSRC_ERR00001_1\t'+aa+'*\nSRC_ERR00001_2\t'+aa[:50]+'*'+aa[50:]+'\nSRC_ERR00002_1\tMKKK\n'+('SRC_ERR00003_1\tMKKK\n' if failed else ''))
        presence=root/'presence.tsv';presence.write_text('sra_accession\tcontigs_status\tcontigs_bytes\nERR00001\tavailable\t1\nERR00002\tnot_found\t0\nERR00003\tavailable\t1\n')
        cfg=json.loads((REPO/'config/logan-protein-batch.example.json').read_text())
        cfg.update(selection={'mode':'explicit_input'},proteins_tsv=str(table),presence_tsv=str(presence),cache=str(root/'cache'),mapping_cache=str(root/'candidates.sqlite'),output=str(root/'out'),
                   sources_file=str(REPO/'scripts/deepclust/source_releases.json'),defaults_file=str(REPO/'scripts/deepclust/runtime_defaults.json'),
                   workers=2,threads_per_worker=1,progress_seconds=1,run_attempts=2,run_retry_delay_seconds=0.01,tblastn=shutil.which('tblastn'),blastdbcmd=shutil.which('blastdbcmd'),
                   existing_contigs={'ERR00001':str(compressed),'ERR00003':str(root/'missing.zst')})
        config=root/'config.json';config.write_text(json.dumps(cfg))
        return cfg,config,compressed,dna

    def call(self,config,action='run'):
        return subprocess.run([sys.executable,str(REPO/'scripts/deepclust/providers/logan/search_logan_proteins.py'),action,'--config',str(config)],capture_output=True,text=True,timeout=60)

    def test_multi_query_stop_symbols_full_contigs_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,config,compressed,dna=self.fixture(root)
            plan=self.call(config,'plan');self.assertEqual(plan.returncode,0,plan.stderr)
            self.assertFalse((root/'out').exists());self.assertFalse((root/'cache').exists())
            result=self.call(config);self.assertEqual(result.returncode,0,result.stderr+result.stdout)
            summary=json.loads((root/'out/summary.json').read_text())
            self.assertEqual(summary['proteins'],{'candidate_found':2,'unavailable':1})
            self.assertEqual(summary['matching_full_contigs'],1)
            self.assertEqual(list(batch.fasta_records(root/'out/matching_full_contigs.fna'))[0][1],dna)
            self.assertTrue(compressed.exists())
            self.assertFalse(list((root/'cache').rglob('*.fna')))
            self.assertFalse(list((root/'cache').rglob('*.zst')))
            self.assertFalse((root/'cache/ERR00001/makeblastdb.log').exists())
            self.assertFalse((root/'out/workers').exists())
            with closing(sqlite3.connect(root/'candidates.sqlite')) as db:
                self.assertEqual(db.execute('SELECT count(*) FROM proteins').fetchone()[0],3)
                best=json.loads(db.execute('SELECT best FROM proteins WHERE protein="SRC_ERR00001_2"').fetchone()[0])
                self.assertEqual(best['qlen'],'121')
            compressed.unlink()
            result=self.call(config);self.assertEqual(result.returncode,0,result.stderr+result.stdout)
            self.assertEqual(json.loads((root/'out/summary.json').read_text())['output_sha256'],summary['output_sha256'])

    def test_failed_run_preserves_success_and_records_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,config,_,_=self.fixture(root,failed=True)
            result=self.call(config);self.assertEqual(result.returncode,1,result.stderr+result.stdout)
            summary=json.loads((root/'out/summary.json').read_text())
            self.assertEqual(summary['runs'],{'complete':1,'failed':1})
            self.assertEqual(summary['proteins'],{'candidate_found':2,'run_failed':1,'unavailable':1})
            with (root/'out/unresolved.tsv').open() as f:missing={r['protein_id']:r for r in csv.DictReader(f,delimiter='\t')}
            self.assertIn('missing.zst',missing['SRC_ERR00003_1']['reason'])

    def test_search_selection_excludes_weak_members_and_different_queries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cfg,_,_,_=self.fixture(root)
            rep=root/'rep.tsv';full=root/'full.tsv'
            rep.write_text('qseqid\tsseqid\tevalue\nQ1\tSRC_ERR00001_1\t0.00974\nQ1\tSRC_ERR00001_2\t0.02\nQ2\tSRC_ERR00002_1\t1e-20\n')
            full.write_text('qseqid\tsseqid\tevalue\nQ1\tSRC_ERR00001_1\t0.001\nQ1\tSRC_ERR00001_2\t1e-20\nQ1\tSRC_ERR00002_1\t1e-20\n')
            cfg['selection']=dict(mode='search_intersection',evalue=0.01,representative_member_hits=str(rep),full_hits=str(full))
            selected,report,audit=batch.selection(cfg,batch.inputs(cfg)[0])
            self.assertEqual([r['protein'] for r in selected],['SRC_ERR00001_1'])
            self.assertEqual(report['excluded_proteins'],2)
            self.assertEqual(len(audit),3)
            self.assertEqual(report['max_selected_representative_evalue'],0.00974)
            cfg['selection']['mode']='search_union'
            selected,report,_=batch.selection(cfg,batch.inputs(cfg)[0])
            self.assertEqual(len(selected),3,'Either qualifying source must be sufficient')
            rep.write_text(rep.read_text().replace('0.00974','0.01'))
            full.write_text(full.read_text().replace('0.001','0.01'))
            selected,_,_=batch.selection(cfg,batch.inputs(cfg)[0])
            self.assertNotIn('SRC_ERR00001_1',{r['protein'] for r in selected},'Cutoff is strict <, not <=')
            del cfg['selection']
            with self.assertRaises(KeyError):batch.selection(cfg,batch.inputs(cfg)[0])


if __name__=='__main__':unittest.main()
