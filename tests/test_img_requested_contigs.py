import csv,hashlib,io,json,sqlite3,sys,tempfile,unittest
from pathlib import Path
from contextlib import redirect_stdout
from scripts.deepclust.providers.img.retrieve_img_requested_contigs import annotation_matches,full_records,retrieve

class RequestedContigTests(unittest.TestCase):
    def test_exact_requested_ids_and_full_contig_preserve_duplicate_input_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=root/'cache';cache.mkdir();gff=root/'source.gff';fasta=root/'source.fna'
            gff.write_text('c\tx\tCDS\t3\t8\t.\t-1\t0\tID=Ga1_gene1;protein_id=alias1\n'
                           'other\tx\tCDS\t1\t3\t.\t+\t0\tID=Ga1_gene10\n')
            fasta.write_text('>c original source header\nAAAACCCCGGGGTTTT\n>other\nACGT\n')
            db=sqlite3.connect(cache/'cache.sqlite');db.execute('create table files(version_key text primary key,project_key text,object_path text,bytes integer,sha256 text,state text,role text)')
            for version,path,role in [('g',gff,'gff'),('n',fasta,'nucleotide')]:db.execute('insert into files values(?,?,?,?,?,?,?)',(version,'IMG_1',str(path),path.stat().st_size,hashlib.sha256(path.read_bytes()).hexdigest(),'complete',role))
            db.commit();db.close();sources=root/'pairs.json';sources.write_text(json.dumps([dict(project='Ga1',project_key='IMG_1',gff_version='g',nucleotide_version='n')]))
            hits=root/'hits.tsv';hits.write_text('member_id\tmember_sequence\tbitscore\nGa1_gene1\tPROTEIN\t20\nGa1_gene1\tPROTEIN\t30\nGa1_missing\tOTHER\t5\n')
            cfg=dict(input=str(hits),source_pairs=str(sources),protein_column='member_id',cache=str(cache),output=str(root/'out'))
            with redirect_stdout(io.StringIO()):summary=retrieve(cfg)
            self.assertEqual((summary['requested_proteins'],summary['found_proteins'],summary['full_contigs']),(2,1,1))
            output=list(csv.DictReader(io.StringIO((root/'out/protein_to_contig.tsv').read_text()),delimiter='\t'))
            self.assertEqual([r['bitscore'] for r in output],['20','30','5']);self.assertEqual(output[0]['member_sequence'],'PROTEIN');self.assertEqual(output[0]['img_contig_length'],'16')
            self.assertIn('AAAACCCCGGGGTTTT',(root/'out/full_contigs.fna').read_text());self.assertNotIn('Ga1_gene10',(root/'out/protein_to_contig.tsv').read_text())
            self.assertFalse(summary['translation_performed'])
            db=sqlite3.connect(cache/'cache.sqlite');self.assertEqual([r[0] for r in db.execute("select name from sqlite_master where type='table'")],['files']);db.close()
    def test_requested_sequence_duplicate_ids_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'x.fna';p.write_text('>c\nACGT\n>c second\nACGT\n')
            with self.assertRaisesRegex(ValueError,'Duplicate requested'):full_records(p,{'c'})
    def test_only_exact_native_attribute_matches(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'x.gff';p.write_text('c\tx\tCDS\t1\t3\t.\t+\t0\tID=Ga1_gene10\n')
            self.assertEqual(annotation_matches(p,{'Ga1_gene1'}),{})

    def test_gzip_sources_with_checksum_names(self):
        import gzip
        with tempfile.TemporaryDirectory() as tmp:
            gff=Path(tmp)/'annotation-hash';fasta=Path(tmp)/'sequence-hash'
            gff.write_bytes(gzip.compress(b'c\tx\tCDS\t1\t3\t.\t+\t0\tID=Ga1_gene1\n'))
            fasta.write_bytes(gzip.compress(b'>c original\nACGTACGT\n'))
            self.assertEqual(annotation_matches(gff,{'Ga1_gene1'})['Ga1_gene1'][0]['contig'],'c')
            self.assertEqual(full_records(fasta,{'c'})['c']['sequence'],'ACGTACGT')

    def test_official_scaffolds_use_taxon_without_annotation_and_keep_missing_occurrences(self):
        from scripts.deepclust.providers.img.img_project_cache import ProjectCache
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=ProjectCache(root/'cache');key=cache.project('Ga1','3301');versions={}
            # Deliberately no protein annotation: the IMG/VR scaffold link is sufficient.
            for role,name,content in [('gff','x.gff','# empty\n'),('nucleotide','x.fna','>c full original\nACGTACGT\n')]:
                path=root/name;path.write_text(content)
                versions[role]=cache.fetch(key,name,path.as_uri(),name,role,path.stat().st_size)[0]
            pair=cache.prepare_sources(key,versions)
            self.assertEqual(cache.db.execute('SELECT count(*) FROM genes').fetchone()[0],0);cache.db.close()
            sources=root/'pairs.json';sources.write_text(json.dumps([dict(project='Ga1',**pair)]))
            hits=root/'hits.tsv';hits.write_text('protein\tnative\ttaxon\tscaffold\tscore\np1\tGa1_gene1\t3301\tc\t20\np1\tGa1_gene1\t3301\tmissing\t30\n')
            cfg=dict(input=str(hits),source_pairs=str(sources),protein_column='protein',native_column='native',taxon_column='taxon',scaffold_column='scaffold',cache=str(root/'cache'),output=str(root/'out'))
            with patch('scripts.deepclust.providers.img.retrieve_img_requested_contigs.annotation_matches',side_effect=AssertionError('No gene annotation scan needed')),redirect_stdout(io.StringIO()):summary=retrieve(cfg)
            rows=list(csv.DictReader((root/'out/protein_to_contig.tsv').open(),delimiter='\t'))
            self.assertEqual([r['score'] for r in rows],['20','30'])
            self.assertEqual([r['img_status'] for r in rows],['found','annotated_scaffold_not_in_source_FASTA'])
            self.assertEqual(summary['full_contigs'],1)
            wrong=root/'wrong.tsv';wrong.write_text(hits.read_text().replace('3301','9999'))
            with self.assertRaisesRegex(ValueError,'taxon/source project mismatch'),redirect_stdout(io.StringIO()):
                retrieve(dict(cfg,input=str(wrong),output=str(root/'wrong-output')))

if __name__=='__main__':unittest.main()
