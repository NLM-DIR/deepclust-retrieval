"""Explicit provider gaps are reported; valid DNA and resume remain lossless."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from img_scaffold_cart import fasta_batch, ScaffoldSequences
from img_missing_fasta import load_report,publish_report,verified_entries
from download_img_scaffold_cart import download,read_export_result,fetch_isolated
from img_scaffold_export_worker import run as export_worker
from run_img_scaffold_downloads import run as rotate
from nucleotide_common import Unresolved

MESSAGE='Fasta file not found.'
ENTRIES=[dict(taxon='1',scaffold='S0',length=4,selection='1 assembled S0',genome_name=''),dict(taxon='1',scaffold='S1',length=7,selection='1 assembled S1',genome_name='')]
MISSING=dict(taxon='1',scaffold='S1',length=7,reason='provider_fasta_file_not_found',provider_message=MESSAGE,source='https://example.org/main.cgi',checked_at='2026-11-11')
MIXED='>1 assembled S0\nACGT\n>1 assembled S1\n'+MESSAGE+'\n'
CONTROLS=dict(max_cart_scaffolds=25000,query=dict(section='ScaffoldCart',page='index'),selection_column='Select',selection_field='scaffold_oid',export_button='_section_ScaffoldCart_exportFasta',full_scaffold_option=['export_type','fna-scaffold'],max_export_scaffolds=10,missing_fasta_messages=[MESSAGE])


def config(root):
    source=root/'source.json';source.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':CONTROLS}}}))
    snapshot=root/'snapshot.json';snapshot.write_text(json.dumps(ENTRIES))
    return dict(output=str(root/'out'),snapshot=str(snapshot),source_settings=str(source),base_url='https://example.org/main.cgi',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,retry_delays_seconds=[],download_workers=1,clear_downloaded_entries=True,scaffold_cache_database=str(root/'shared.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1,skip_missing_fasta=True,missing_fasta_report=str(root/'global_missing.tsv'))


class MissingFastaTests(unittest.TestCase):
    def test_only_exact_scaffold_message_is_skipped(self):
        wanted={(e['taxon'],e['scaffold']):e for e in ENTRIES}
        result=fasta_batch(MIXED,wanted,[MESSAGE])
        self.assertEqual(result,{('1','S0'):'ACGT'})
        self.assertEqual(set(result.unavailable),{('1','S1')})
        with self.assertRaises(Unresolved):fasta_batch(MIXED,wanted)
        with self.assertRaises(Unresolved):fasta_batch(MIXED.replace(MESSAGE,'ACGTXXX'),wanted,[MESSAGE])
        with self.assertRaises(Unresolved):fasta_batch(MIXED.replace('assembled S1','assembled WRONG'),wanted,[MESSAGE])
        with self.assertRaises(Unresolved):fasta_batch('>1 assembled S1\n'+MESSAGE+'\n',wanted,[MESSAGE])

    def test_common_report_keeps_the_latest_observation_across_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'missing.tsv'
            newer={**MISSING,'checked_at':'2026-11-11T09:00:00-05:00'}
            older={**MISSING,'checked_at':'2026-11-11T13:00:00+00:00'}
            publish_report(path,[newer]);publish_report(path,[older])
            self.assertEqual(load_report(path)[0]['checked_at'],newer['checked_at'])

    def test_sidecar_is_required_to_account_for_missing_dna(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);path=root/'result.fna';path.write_text('>1|S0\nACGT\n')
            with self.assertRaises(ValueError):read_export_result(path,ENTRIES,[MESSAGE])
            Path(str(path)+'.unavailable.json').write_text(json.dumps([MISSING]))
            self.assertEqual(read_export_result(path,ENTRIES,[MESSAGE]),{('1','S0'):'ACGT'})
            with self.assertRaises(ValueError):read_export_result(path,ENTRIES,[])
            path.write_text('');Path(str(path)+'.unavailable.json').write_text(json.dumps([{**MISSING,**{k:e[k] for k in ['taxon','scaffold','length']}} for e in ENTRIES]))
            result=read_export_result(path,ENTRIES,[MESSAGE]);self.assertFalse(result);self.assertEqual(len(result.unavailable),2)

    def test_report_and_valid_dna_are_durable_before_cart_cleanup_and_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);cfg=config(root)
            rows=[dict(Select='<input type="checkbox" name="scaffold_oid" value="'+e['selection']+'">') for e in ENTRIES]
            class Web:
                def __init__(self,*a):self.base_url=cfg['base_url']
                def request(self,*a):return '',self.base_url
            def cleanup(web,ctl,selections):
                self.assertEqual(selections,{e['selection'] for e in ENTRIES})
                self.assertEqual(len(load_report(cfg['missing_fasta_report'])),1)
                out=Path(cfg['output']);self.assertTrue((out/'download_verified.json').exists())
                self.assertEqual(verified_entries(out,ENTRIES)[0],[ENTRIES[0]])
            result=ScaffoldSequences({('1','S0'):'ACGT'},unavailable={('1','S1'):MISSING})
            with patch('download_img_scaffold_cart.ImgWeb',Web),patch('download_img_scaffold_cart.table_records',side_effect=[rows,rows,[]]),patch('download_img_scaffold_cart.export_existing',return_value=result),patch('download_img_scaffold_cart.remove_cart_selections',side_effect=cleanup):
                state=download(cfg)
            self.assertEqual(state['downloaded_scaffolds'],1);self.assertEqual(state['unavailable_scaffolds'],1);self.assertEqual(state['processed_scaffolds'],2)
            receipt=json.loads((Path(cfg['output'])/'download_verified.json').read_text())
            self.assertFalse(receipt['all_snapshot_ids_and_full_lengths_verified']);self.assertTrue(receipt['all_snapshot_ids_accounted_for'])
            with patch('download_img_scaffold_cart.ImgWeb',Web),patch('download_img_scaffold_cart.table_records',return_value=[]),patch('download_img_scaffold_cart.export_existing',side_effect=AssertionError('Already processed records must not be fetched again')),patch('download_img_scaffold_cart.remove_cart_selections'):
                resumed=download(cfg)
            self.assertEqual(resumed['downloaded_scaffolds'],1);self.assertEqual(resumed['unavailable_scaffolds'],1)
            self.assertEqual(len(load_report(cfg['missing_fasta_report'])),1)

    def test_isolated_worker_preserves_partial_valid_response(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);cfg=config(root);Path(cfg['output']).mkdir()
            cfg.update(export_python=sys.executable,export_timeout_seconds=20)
            class Web:
                def __init__(self,*a):self.base_url=cfg['base_url']
                def request(self,method,url,fields=()):
                    if method=='post':return MIXED,url
                    return '<form method="post"><input name="export_type" value="fna-scaffold"><input type="submit" name="_section_ScaffoldCart_exportFasta" value="Fasta"></form>',url
            def child(command,**kwargs):
                job=json.loads(Path(command[-1]).read_text())
                with patch('img_scaffold_export_worker.ImgWeb',Web):export_worker(job)
                return types.SimpleNamespace(returncode=0)
            with patch('download_img_scaffold_cart.subprocess.run',side_effect=child):result=fetch_isolated(cfg,ENTRIES)
            self.assertEqual(result,{('1','S0'):'ACGT'});self.assertEqual(set(result.unavailable),{('1','S1')})

    def test_rotating_controller_counts_success_and_missing_separately(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);d=config(root);cfg=dict(output=str(root/'rotation'),entries=d['snapshot'],cart_capacity=5000,cart_upload_size=100,cart_lock=str(root/'cart.lock'),progress_interval=100,python=sys.executable,download=d,cart_retry_delays_seconds=[])
            web=types.SimpleNamespace(session=types.SimpleNamespace(close=lambda:None))
            class Cache:
                def __init__(self,*a):pass
                def get(self,taxon,scaffold,length):
                    if scaffold=='S1':raise AssertionError('Missing scaffold cannot be required as DNA')
                    return 'ACGT'
                def close(self):pass
            def child(command,**kwargs):
                job=json.loads(Path(command[-1]).read_text());out=Path(job['output']);out.mkdir(parents=True,exist_ok=True);fasta=out/'full_scaffolds.fna';fasta.write_text('>1|S0\nACGT\n')
                publish_report(out/'unavailable_scaffolds.tsv',[MISSING])
                (out/'download_verified.json').write_text(json.dumps(dict(scaffolds=1,unavailable_scaffolds=1,fasta_sha256=hashlib.sha256(fasta.read_bytes()).hexdigest(),unavailable_report_sha256=hashlib.sha256((out/'unavailable_scaffolds.tsv').read_bytes()).hexdigest())))
                (out/'cart_cleanup_verified.json').write_text('{}')
                return types.SimpleNamespace(returncode=0)
            with patch('run_img_scaffold_downloads.prepare',return_value=(dict(cart_batches=1),ENTRIES)),patch('run_img_scaffold_downloads.ImgWeb',return_value=web),patch('run_img_scaffold_downloads.cart_members',return_value={'1|S0','1|S1'}),patch('run_img_scaffold_downloads.subprocess.run',side_effect=child),patch('run_img_scaffold_downloads.ContigCache',Cache):rotate(cfg)
            done=json.loads((root/'rotation/completion.json').read_text())
            self.assertEqual(done['requested_scaffolds'],2);self.assertEqual(done['scaffolds'],1);self.assertEqual(done['unavailable_scaffolds'],1);self.assertEqual(done['nucleotides'],4);self.assertTrue(done['all_requested_scaffolds_accounted_for'])


if __name__=='__main__':unittest.main()
