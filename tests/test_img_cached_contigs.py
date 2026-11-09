"""Cache-only IMG batch extraction: exact IDs, full records, and version pins."""
import csv
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
import time
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from img_project_cache import ProjectCache
from img_cached_contigs import run


class ImgCachedContigTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name);self.cache=self.root/'cache'
        self.writer=ProjectCache(self.cache);self.project=self.writer.project('Ga0000001','3300000001')
        self.gff=self.root/'genes.gff';self.gff.write_text('contig1\tfixture\tCDS\t4\t9\t.\t+\t0\tID=Ga0000001_gene1;protein_id=12345\n')
        self.gv,_,_=self.writer.fetch(self.project,'gff',self.gff.as_uri(),'genes.gff','gff',self.gff.stat().st_size)
        self.fasta=self.root/'assembly.fna';self.fasta.write_text('>contig1 original\nACGTACGTACGT\n')
        self.version,_,_=self.writer.fetch(self.project,'fasta1',self.fasta.as_uri(),'assembly.fna','nucleotide',self.fasta.stat().st_size)
        self.writer.index_project(self.project,self.gv,self.version)

    def tearDown(self):
        self.writer.db.close();self.temp.cleanup()

    def args(self,input,output,**changes):
        values=dict(accessions=None,blast=input,headerless=False,fields=None,protein_column='sseqid',
                    project=None,project_column=None,nucleotide_version=None,cache=self.cache,
                    output=self.root/output,resume=False,verify_objects=True)
        values.update(changes);return SimpleNamespace(**values)

    def test_full_contig_dedup_and_all_blast_columns_preserved(self):
        file=self.root/'hits.tsv';file.write_text('qseqid\tsseqid\tbitscore\tmember_sequence\n'
            'q1\tEnvironmental_JGI_Aquatic_Ga0000001_gene1\t42\tABC\n'
            'q2\tEnvironmental_JGI_Aquatic_Ga0000001_gene1\t50\tDEF\n'
            'q3\tGa9999999_gene1\t12\tGHI\n')
        with patch('requests.get',side_effect=AssertionError('Unexpected network request')):
            result=run(self.args(file,'out'))
        self.assertEqual((result['requested_proteins'],result['found_proteins'],result['full_contigs']),(2,1,1))
        with (self.root/'out/protein_to_contig.tsv').open() as handle:rows=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual([row['member_sequence'] for row in rows],['ABC','DEF','GHI'])
        self.assertEqual(rows[0]['img_contig_length'],'12')
        self.assertEqual(rows[-1]['img_status'],'project_not_cached')
        self.assertEqual((self.root/'out/full_contigs.fna').read_text().splitlines()[-1],'ACGTACGTACGT')

    def test_native_numeric_gene_with_project_and_readonly(self):
        c=ProjectCache(self.cache,readonly=True)
        self.assertEqual(c.retrieve_gene('3300000001','12345')[0]['sequence'],'ACGTACGTACGT')
        with self.assertRaises(sqlite3.OperationalError):c.db.execute('CREATE TABLE forbidden(x)')
        c.db.close()
        file=self.root/'ids.txt';file.write_text('12345\n')
        result=run(self.args(None,'numeric',accessions=file,project='3300000001'))
        self.assertEqual(result['found_proteins'],1)

    def test_multiple_immutable_versions_are_retained_and_can_be_pinned(self):
        new=self.root/'new.fna';new.write_text('>contig1 original\nACGTACGTACGA\n')
        version,_,_=self.writer.fetch(self.project,'fasta2',new.as_uri(),'new.fna','nucleotide',new.stat().st_size)
        self.writer.index_project(self.project,self.gv,version)
        file=self.root/'ids.txt';file.write_text('Ga0000001_gene1\n')
        all_versions=run(self.args(None,'all_versions',accessions=file))
        self.assertEqual(all_versions['full_contigs'],2)
        pinned=run(self.args(None,'pinned',accessions=file,nucleotide_version=version))
        self.assertEqual(pinned['full_contigs'],1)
        self.assertTrue((self.root/'pinned/full_contigs.fna').read_text().endswith('ACGTACGTACGA\n'))

    def test_parallel_project_metadata_writers_keep_json_and_database_consistent(self):
        original_write=Path.write_text
        def slow_write(path,*args,**kwargs):
            result=original_write(path,*args,**kwargs)
            if path.name=='metadata.json.tmp':time.sleep(.003)
            return result
        def update(writer):
            cache=ProjectCache(self.cache)
            try:
                for revision in range(6):cache.project('Ga0000001','3300000001',metadata=dict(writer=writer,revision=revision))
            finally:cache.db.close()
        with patch.object(Path,'write_text',slow_write),ThreadPoolExecutor(max_workers=6) as pool:list(pool.map(update,range(6)))
        stored=json.loads(self.writer.db.execute('SELECT metadata FROM projects WHERE project_key=?',(self.project,)).fetchone()[0])
        mirrored=json.loads((self.cache/'projects'/self.project/'metadata.json').read_text())
        self.assertEqual(mirrored,stored)


if __name__=='__main__':unittest.main()
