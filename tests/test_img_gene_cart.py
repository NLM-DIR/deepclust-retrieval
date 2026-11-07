"""Batch metadata mapping and sequence acquisition through normal IMG cart forms."""
from pathlib import Path
import json
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs,urlsplit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
sys.path.insert(0,str(Path(__file__).parent))
from img_gene_cart import map_genes, remove_cart_selections
from img_scaffold_cart import export_cart
from nucleotide_common import Unresolved
from img_scaffold_batch import process
from img_scaffold_cache import ScaffoldCache
from img_scaffold_web import ImgWeb
from script_config import source_setting
from test_img_scaffold_retrieval import WebFixture,BASE,TAXON,DNA


class BatchSession(WebFixture):
    def __init__(self):
        super().__init__()
        self.genes=['3300000099 assembled prior_gene']

    def request(self,method,url,params=None,data=None,**kwargs):
        q=parse_qs(urlsplit(url).query)
        for k,v in params or data or []:q.setdefault(k,[]).append(v)
        section=q.get('section',[''])[0]
        if section!='GeneCartStor' and q.get('table')!=['genes']:
            return super().request(method,url,params,data,**kwargs)
        self.calls.append((method,url,params,data))
        if q.get('table')==['genes']:
            rows=[]
            for gene in self.genes:
                taxon,_,native=gene.split()
                number=native[-1] if native[-1].isdigit() else '0'
                rows.append({'GeneID':gene,'GenomeID':taxon,'ScaffoldID':'contig'+number,'ScaffoldLengthbp':12})
            text=json.dumps({'records':rows,'totalRecords':len(rows)})
        else:
            files=kwargs.get('files')
            if files:
                self.genes.extend(x for x in next(iter(files.values()))[1].splitlines()[1:] if x not in self.genes)
            text=('<script>var ds=new YAHOO.util.DataSource("json_proxy.cgi?table=genes&");var c={initialRequest:"startIndex=0&results=50"};</script>'
                  '<form method="post" action="main.cgi"><input name="section" value="GeneCartStor" type="hidden">'
                  '<input type="file" name="uploadFile"><input type="submit" name="_section_GeneCartStor_uploadGeneCart" value="Upload from File">'
                  '<input type="checkbox" name="scaffold_field_col" value="scaffold_oid">'
                  '<input type="checkbox" name="scaffold_field_col" value="seq_length">'
                  '<input type="submit" name="_section_GeneCartStor_setGeneOutputCol" value="Display Genes Again"></form>')
        return SimpleNamespace(status_code=200,text=text,content=text.encode(),headers={},url=url,close=lambda:None)


class GeneCartBatchTests(unittest.TestCase):
    def web(self,session):
        return ImgWeb(BASE,None,1,3,source_setting('img_scaffold_retrieval.py','queries'),0,session)

    def test_repeated_remove_buttons_in_same_form_submit_only_selected_entries(self):
        controls=source_setting('img_scaffold_retrieval.py','queries')['scaffold_cart']
        button='<input type="submit" name="'+controls['remove_button']+'" value="Remove Selected">'
        html='<form action="main.cgi" method="post">'+button+button+'</form>'
        web=SimpleNamespace(base_url=BASE,request=unittest.mock.Mock(return_value=(html,BASE)))
        remove_cart_selections(web,controls,{'3300000001 assembled contig1'})
        self.assertEqual(web.request.call_count,2)
        self.assertEqual(web.request.call_args.args[2],[
            ('scaffold_oid','3300000001 assembled contig1'),
            (controls['remove_button'],'Remove Selected')])

    def test_cleanup_failure_preserves_validated_multi_scaffold_export(self):
        web=self.web(WebFixture())
        with patch('img_gene_cart.remove_cart_selections',side_effect=Unresolved('network_error')):
            with self.assertWarnsRegex(UserWarning,'cart cleanup failed'):
                records=export_cart(web,TAXON,[dict(scaffold=s,url=BASE) for s in ('contig1','contig2')],cleanup=True)
        self.assertEqual({r['scaffold'] for r in records},{'contig1','contig2'})
        self.assertTrue(all(r['sequence']==DNA for r in records))
        self.assertTrue(all(r['evidence']['cleanup_error']=='network_error' for r in records))

    def test_scaffold_export_splits_at_provider_limit(self):
        session=WebFixture();web=self.web(session)
        wanted=[dict(scaffold='contig'+str(i),url=BASE) for i in range(25)]
        records=export_cart(web,TAXON,wanted)
        exports=[parse_qs(urlsplit(url).query) for method,url,params,data in session.calls
                 if data and any(n=='_section_ScaffoldCart_exportFasta' for n,v in data)]
        self.assertEqual(len(records),25)
        self.assertEqual(len(exports),3)
        self.assertEqual({r['scaffold'] for r in records},{r['scaffold'] for r in wanted})

    def test_batch_metadata_preserves_exact_taxon_gene_scaffold_and_other_cart_entries(self):
        session=BatchSession()
        records,missing,added=map_genes(self.web(session),[(TAXON,'gene1'),(TAXON,'gene2')])
        self.assertEqual(missing,[])
        self.assertEqual({(r['gene'],r['scaffold'],r['length']) for r in records},{('gene1','contig1',12),('gene2','contig2',12)})
        self.assertNotIn('3300000099 assembled prior_gene',added)
        self.assertEqual(len(added),2)

    def test_bulk_process_retrieves_two_contigs_and_commits_shared_metadata(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);cache=ScaffoldCache(root/'cache');db=sqlite3.connect(root/'state.sqlite')
            db.execute('CREATE TABLE tasks(protein TEXT PRIMARY KEY,native TEXT,taxon TEXT,status TEXT,detail TEXT,priority INTEGER,score REAL,updated TEXT)')
            db.execute('CREATE TABLE contigs(taxon TEXT,scaffold TEXT,length INTEGER,PRIMARY KEY(taxon,scaffold))')
            db.executemany('INSERT INTO tasks VALUES (?,?,?,?,?,?,?,?)',[(g,g,TAXON,'pending','',0,42,'') for g in ['gene1','gene2']]);db.commit()
            args=SimpleNamespace(output=root,cache=root/'cache',release='fixture',batch_size=2,max_proteins=0,
                                 base_url=BASE,cookie_file=None,timeout=1,max_hops=3,request_interval=0,
                                 max_projects_per_batch=20,network_retries=0,retry_seconds=0)
            web=self.web(BatchSession())
            with patch('img_scaffold_batch.ImgWeb',return_value=web),patch('img_scaffold_batch.remove_cart_selections') as cleanup,patch('img_gene_cart.remove_cart_selections',cleanup):
                self.assertTrue(process(args,db,cache))
            self.assertEqual(db.execute("SELECT COUNT(*) FROM tasks WHERE status='downloaded'").fetchone()[0],2)
            self.assertEqual(db.execute('SELECT COUNT(*) FROM contigs').fetchone()[0],2)
            self.assertEqual(cache.get('fixture',TAXON,'gene1')[0]['sequence'],DNA)
            self.assertEqual(cache.metadata('fixture',TAXON,'gene2')[0]['scaffold'],'contig2')
            self.assertTrue(cleanup.called)
            cache.db.close();db.close()


if __name__=='__main__':unittest.main()
