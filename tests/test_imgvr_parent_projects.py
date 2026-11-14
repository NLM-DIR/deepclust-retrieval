import csv,importlib.util,json,sys,tempfile,unittest
from pathlib import Path
from scripts.deepclust.providers.imgvr.acquire_imgvr_parent_projects import select_files,target_rows

def inventory(files):return {'organisms':[{'id':'org','top_hit':{'_id':'top'},'file_total':len(files),'files':files}]}
def file(name,role=None,status='RESTORED',project='Ga1',taxon='3301'):
    img={'analysis_project_id':project,'taxon_oid':taxon}
    if role:img['file_type']=role
    return {'_id':name,'file_name':name,'file_size':10,'md5sum':'a'*32,'file_status':status,'metadata':{'img':img}}

class ParentProjectTests(unittest.TestCase):
    def test_pair_excludes_cds_and_wrong_project_taxon(self):
        files=[file('x.assembled.gff'),file('x.assembled.fna'),file('genes.fna'),file('other.fna',taxon='9999'),file('wrong.gff',project='Ga2')]
        result=select_files(inventory(files),'Ga1','3301')
        self.assertEqual({x['file_name'] for x in result},{'x.assembled.gff','x.assembled.fna'})
    def test_ready_pair_precedes_archived_bundle(self):
        files=[file('bundle.tar.gz','download_bundle','PURGED'),file('x.gff'),file('x.fna')]
        self.assertEqual({x['role'] for x in select_files(inventory(files),'Ga1','3301')},{'gff','nucleotide'})
    def test_alternative_gold_fields_and_exact_taxon_bundle(self):
        bundle=file('3301.tar.gz',status='PURGED');bundle['metadata']['img']={'gold_analysis_project_id':'Ga1','gold_id':'Ga1','taxon_oid':3301}
        binfile=file('3301_9.tar.gz',status='PURGED');binfile['metadata']['img']={'gold_id':'Ga1','taxon_oid':3301}
        result=select_files(inventory([bundle,binfile]),'Ga1','3301')
        self.assertEqual([r['file_name'] for r in result],['3301.tar.gz'])
    def test_functional_gff_precedes_feature_only_gff(self):
        f=file('Ga1_functional_annotation.gff');f['file_size']=1000
        result=select_files(inventory([f,file('Ga1_rfam.gff'),file('Ga1_contigs.fna')]),'Ga1','3301')
        self.assertEqual({r['file_name'] for r in result},{'Ga1_functional_annotation.gff','Ga1_contigs.fna'})
    def test_incomplete_or_truncated_source_is_rejected(self):
        with self.assertRaises(ValueError):select_files(inventory([file('genes.fna')]),'Ga1','3301')
        data=inventory([file('bundle.tar.gz','download_bundle')]);data['organisms'][0]['file_total']=2
        with self.assertRaises(ValueError):select_files(data,'Ga1','3301')
    def test_exact_parent_selection_deduplicates_projects_and_excludes_candidates(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'rows.tsv';fields=['member_id','imgvr_identifier_class','imgvr_sequence_kind','imgvr_exported','imgvr_native_gene','imgvr_taxon']
            with p.open('w') as f:
                w=csv.writer(f,delimiter='\t');w.writerow(fields);w.writerows([['p1','Ga','proviral_region','1','Ga1_gene1','3301'],['p2','Ga','proviral_region','1','Ga1_gene2','3301'],['p3','legacy','proviral_region','1','old_gene','3302']])
            _,rows,projects=target_rows(p,{'Ga','numeric'});self.assertEqual(len(rows),2);self.assertEqual(projects,{'Ga1':{'taxon':'3301','proteins':{'p1','p2'}}})

class ParentWorkerContractTests(unittest.TestCase):
    def test_ready_projects_download_when_restoration_auth_fails_and_resume_uses_cache(self):
        import contextlib,io,hashlib
        from unittest.mock import patch
        import scripts.deepclust.providers.imgvr.acquire_imgvr_parent_projects as worker
        class Response:
            status_code=200;headers={}
            def __init__(self,data=None,content=b''):self.data=data;self.content=content
            def json(self):return self.data
            def raise_for_status(self):pass
            def iter_content(self,_):yield self.content
            def close(self):pass
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);work=root/'work';token=root/'token';token.write_text('fixture-opaque-token');hits=root/'input.tsv';events=[];payload={}
            fields=['member_id','imgvr_identifier_class','imgvr_sequence_kind','imgvr_exported','imgvr_native_gene','imgvr_taxon','imgvr_original_scaffold']
            with hits.open('w') as f:
                w=csv.writer(f,delimiter='\t');w.writerow(fields)
                for n in [1,2]:w.writerow([f'Ga{n}_gene1','Ga','proviral_region','1',f'Ga{n}_gene1',f'330{n}',f'contig{n}'])
            config={'input':str(hits),'identifier_classes':['Ga','numeric'],'cache':str(root/'cache'),'token_file':str(token),'workdir':str(work),'inventory_url':'https://files.jgi.doe.gov/img_file_list/','download_base_url':'https://files-download.jgi.doe.gov/download_files/','inventory_timeout':[1,1],'inventory_attempts':1,'inventory_retry_seconds':.01,'poll_seconds':.01,'retry_seconds':.01,'max_wait_hours':1};cfg=root/'job.json';cfg.write_text(json.dumps(config))
            def get(url,**kw):
                if 'img_file_list' in url:
                    n=int(kw['params']['img_taxon_oid'][-1]);events.append(('inventory',n));items=[]
                    for role in ['gff','fna']:
                        data=(f'contig{n}\tx\tCDS\t1\t12\t.\t+\t0\tID=Ga{n}_gene1\n' if role=='gff' else f'>contig{n}\nATGAAATTTCCC\n').encode();fid=f'{n}.{role}';payload[fid]=data
                        items.append({'_id':fid,'file_name':f'{n}.assembled.{role}','file_size':len(data),'md5sum':hashlib.md5(data).hexdigest(),'file_status':'RESTORED','metadata':{'img':{'analysis_project_id':f'Ga{n}','taxon_oid':f'330{n}'}}})
                    return Response({'organisms':[{'id':f'org{n}','top_hit':{'_id':f'top{n}'},'files':items,'file_total':2}]})
                fid=url.rstrip('/').split('/')[-1];events.append(('download',fid));return Response(content=payload[fid])
            with patch.object(sys,'argv',['worker','--config',str(cfg)]),patch.object(worker.requests,'get',side_effect=get),patch.object(worker,'restore',side_effect=PermissionError('fixture archive auth')),patch('scripts.deepclust.providers.img.img_project_cache.ProjectCache.index_project',side_effect=AssertionError('Whole-project indexing forbidden')),contextlib.redirect_stdout(io.StringIO()):worker.main()
            state=json.loads((work/'status.json').read_text());self.assertEqual(state['stage'],'complete');self.assertEqual(state['parent_extraction']['exact_original_scaffold_proteins'],2);self.assertEqual(events[:2],[('inventory',1),('inventory',2)])
            with patch.object(sys,'argv',['worker','--config',str(cfg)]),patch.object(worker.requests,'get',side_effect=AssertionError('Unexpected second download')),patch.object(worker,'restore',side_effect=PermissionError('fixture archive auth')),patch('scripts.deepclust.providers.img.img_project_cache.ProjectCache.index_project',side_effect=AssertionError('Whole-project indexing forbidden')),contextlib.redirect_stdout(io.StringIO()):worker.main()
            state=json.loads((work/'status.json').read_text());self.assertEqual(state['stage'],'complete');self.assertEqual(state['parent_extraction']['exact_original_scaffold_proteins'],2)

class ParentBundleSourceTests(unittest.TestCase):
    def test_full_bundle_selects_functional_annotation_without_indexing(self):
        import io,tarfile
        from scripts.deepclust.providers.img.img_project_cache import ProjectCache
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=ProjectCache(root/'cache');project=cache.project('Ga1','3301');bundle=root/'3301.tar.gz'
            files={'Ga1_a_rfam.gff':b'contig1\tx\tncRNA\t1\t3\t.\t+\t0\tID=rfam1\n','Ga1_functional_annotation.gff':b'contig1\tx\tCDS\t1\t3\t.\t+\t0\tID=Ga1_gene1\n','Ga1_contigs.fna':b'>contig1\nATGAAATTTCCC\n'}
            with tarfile.open(bundle,'w:gz') as archive:
                for name,data in files.items():
                    member=tarfile.TarInfo(name);member.size=len(data);archive.addfile(member,io.BytesIO(data))
            version,_,_=cache.fetch(project,'bundle',bundle.as_uri(),bundle.name,'bundle',bundle.stat().st_size,acquisition_mode='whole_project');selected=cache.unpack_bundle(project,version)
            from scripts.deepclust.providers.img.retrieve_img_requested_contigs import annotation_matches,full_records
            self.assertEqual(set(annotation_matches(cache.cached(selected['gff']),{'Ga1_gene1'})),{'Ga1_gene1'})
            self.assertEqual(full_records(cache.cached(selected['nucleotide']),{'contig1'})['contig1']['sequence'],'ATGAAATTTCCC')
            self.assertEqual(cache.db.execute('SELECT count(*) FROM genes').fetchone()[0],0)
            self.assertEqual(cache.db.execute('SELECT count(*) FROM indexes').fetchone()[0],0)
            cache.db.close()

if __name__=='__main__':unittest.main()
