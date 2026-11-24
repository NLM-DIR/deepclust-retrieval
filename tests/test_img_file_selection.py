import sys,tempfile,unittest
from pathlib import Path
from scripts.deepclust.providers.img.img_file_selection import select_project_files
from scripts.deepclust.providers.img.img_project_cache import ProjectCache

def entry(name,role,status='RESTORED',size=10):
    return dict(file_id=name,file_name=name,role=role,file_status=status,bytes=size)

class FileSelectionTests(unittest.TestCase):
    def test_project_membership_uses_object_without_symlink(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=ProjectCache(root/'cache');project=cache.project('Ga1')
            source=root/'source.fna';source.write_text('>contig\nACGT\n')
            version,path,_=cache.fetch(project,'fixture',source.as_uri(),source.name,'nucleotide',source.stat().st_size)
            self.assertEqual(path.read_bytes(),source.read_bytes())
            self.assertEqual(cache.db.execute('SELECT object_path FROM files WHERE version_key=?',(version,)).fetchone()[0],str(path))
            self.assertEqual(cache.db.execute('SELECT count(*) FROM project_files WHERE project_key=?',(project,)).fetchone()[0],1)
            self.assertFalse(any(item.is_symlink() for item in (root/'cache').rglob('*')))
            cache.db.close()
    def test_archived_complete_annotation_beats_ready_rna_track(self):
        rows=[entry('Ga1_rfam_rrna.gff','gff'),entry('Ga1_functional_annotation.gff','gff','PURGED',1000),entry('Ga1_contigs.fna','nucleotide')]
        self.assertEqual(select_project_files(rows)[0]['file_name'],'Ga1_functional_annotation.gff')
    def test_matching_annotated_fna_beats_ready_raw_contigs(self):
        rows=[entry('123.assembled.gff','gff'),entry('123.assembled.fna','nucleotide','PURGED',1000),entry('final.contigs.fasta','nucleotide')]
        self.assertEqual(select_project_files(rows)[1]['file_name'],'123.assembled.fna')
    def test_no_compatible_pair_rejects_raw_fasta_and_rna_tracks(self):
        for rows in [[entry('123.assembled.gff','gff'),entry('final.contigs.fasta','nucleotide')],[entry('Ga1_rfam.gff','gff'),entry('Ga1_contigs.fna','nucleotide')]]:
            with self.assertRaises(ValueError):select_project_files(rows)

class IndexValidationTests(unittest.TestCase):
    def test_bad_source_pairs_cannot_publish_complete_index(self):
        for gff in ['c\tx\trRNA\t1\t3\t.\t+\t0\tID=rna\n','missing\tx\tCDS\t1\t3\t.\t+\t0\tID=Ga1_gene\n']:
            with self.subTest(gff=gff),tempfile.TemporaryDirectory() as tmp:
                root=Path(tmp);cache=ProjectCache(root/'cache');key=cache.project('Ga1');gp=root/'g.gff';gp.write_text(gff);fp=root/'g.fna';fp.write_text('>c\nACGT\n')
                gv,_,_=cache.fetch(key,'g',gp.as_uri(),gp.name,'gff',gp.stat().st_size);nv,_,_=cache.fetch(key,'n',fp.as_uri(),fp.name,'nucleotide',fp.stat().st_size)
                with self.assertRaises(ValueError):cache.index_project(key,gv,nv)
                self.assertEqual(cache.db.execute("select count(*) from indexes where status='complete'").fetchone()[0],0)
                self.assertEqual(cache.db.execute('select count(*) from genes').fetchone()[0],0)
                cache.db.close()

    def test_legacy_false_complete_index_is_not_reused(self):
        with tempfile.TemporaryDirectory() as tmp:
            cache=ProjectCache(Path(tmp)/'cache');key=cache.project('Ga1')
            cache.db.execute("INSERT INTO files VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",(key,'n','id','x.fna','nucleotide',5,None,'hash','unused','complete','file:///unused',0))
            cache.db.execute("INSERT INTO indexes VALUES (?,?,?,?,?)",(key,'g','n','complete',0))
            cache.db.commit()
            self.assertFalse(cache.has_compatible_index('Ga1'))
            with self.assertRaisesRegex(ValueError,'Existing index is incompatible'):
                cache.index_project(key,'g','n')
            cache.db.close()

class RepairDriverTests(unittest.TestCase):
    def test_cached_repair_preserves_hits_and_keeps_archived_project_unresolved(self):
        import contextlib,io,json,hashlib,csv
        from unittest.mock import patch
        import scripts.deepclust.providers.img.repair_img_project_indexes as driver
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=ProjectCache(root/'cache');key=cache.project('Ga1','3301');files=[]
            for name,role,content in [('x.assembled.gff','gff','c\tx\tCDS\t1\t3\t.\t+\t0\tID=Ga1_gene1\n'),('x.assembled.fna','nucleotide','>c\nACGTACGT\n')]:
                path=root/name;path.write_text(content);md5=hashlib.md5(path.read_bytes()).hexdigest();cache.fetch(key,name,path.as_uri(),name,role,path.stat().st_size,md5)
                files.append(dict(file_id=name,file_name=name,role=role,bytes=path.stat().st_size,md5=md5,file_status='RESTORED'))
            cache.db.close();plan=root/'plan.json';plan.write_text(json.dumps([dict(project='Ga1',taxon='3301',files=files),dict(project='Ga2',taxon='3302',files=[dict(file_name='3302.tar.gz',file_status='PURGED')])]))
            hits=root/'hits.tsv';hits.write_text('member_id\tmember_sequence\tbitscore\nGa1_gene1\tAAA\t20\nGa1_gene1\tAAA\t30\nGa2_gene1\tBBB\t10\n');token=root/'token';token.write_text('fixture-token')
            cfg=dict(workdir=str(root/'work'),plan=str(plan),input=str(hits),protein_column='member_id',cache=str(root/'cache'),token_file=str(token),download_base_url='https://files-download.jgi.doe.gov/download_files/',download_workers=2);config=root/'config.json';config.write_text(json.dumps(cfg))
            with patch.object(sys,'argv',['repair','--config',str(config)]),patch('requests.get',side_effect=AssertionError('Unexpected cache redownload')),patch('scripts.deepclust.providers.img.img_project_cache.ProjectCache.index_project',side_effect=AssertionError('Whole-project indexing forbidden')),contextlib.redirect_stdout(io.StringIO()):driver.main()
            result=json.loads((root/'work/status.json').read_text());self.assertEqual(result['stage'],'finished_with_unresolved');self.assertEqual(result['projects']['Ga1']['state'],'sources_cached');self.assertEqual(result['projects']['Ga2']['state'],'restoration_required');self.assertEqual(result['extraction']['found_proteins'],1)
            rows=list(csv.DictReader(io.StringIO((root/'work/retrieved/protein_to_contig.tsv').read_text()),delimiter='\t'));self.assertEqual([r['bitscore'] for r in rows],['20','30','10']);self.assertEqual([r['member_sequence'] for r in rows],['AAA','AAA','BBB']);self.assertIn('ACGTACGT',(root/'work/retrieved/full_contigs.fna').read_text())
