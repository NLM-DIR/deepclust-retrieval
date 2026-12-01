import contextlib
import csv
import io
import json
from pathlib import Path
import sqlite3
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch, Mock

from scripts.deepclust.retrieval import metadata_mapping as m


class MetadataMappingTests(unittest.TestCase):

    def config(self):
        return dict(contact_email='fixture@example.org', max_parallel_providers=2, progress_seconds=1,
            sources_file=None, defaults_file=None, mapping_only=dict(batch_size=50,cache_timeout_seconds=30),
            providers={'agnostos':{},'nr':dict(mapping_mode='public_only'),'mgnify':{}})

    def execute(self, root, rows, cfg=None, output='out', plan=False):
        cfg = cfg or self.config()
        inp=root/'ids.txt'; inp.write_text('\n'.join(p for p,_ in rows)+'\n')
        config=root/'config.json'; config.write_text(json.dumps(cfg))
        args=SimpleNamespace(input=inp,config=config,cache=root/'cache',output=root/output,provider=None,plan=plan)
        with contextlib.redirect_stdout(io.StringIO()):
            status=m.run(args,cfg,rows)
        return status, json.loads((args.output/'report.json').read_text()) if not plan else None


    def test_partial_metadata_survives_failure_and_conflicting_lengths_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            store=m.Store(Path(tmp)/'m.sqlite',30)
            try:
                r=m.record('c',123,'genomic_scaffold',{})
                store.put('v','p','id',m.outcome([r],complete=False))
                value=store.put('v','p','id',m.outcome(reason='timeout',complete=False))
                self.assertEqual(value['records'][0]['nucleotide_length'],123)
                with self.assertRaises(ValueError):
                    store.put('v','p','id',m.outcome([dict(r,nucleotide_length=122)]))
            finally:store.close()

    def test_plan_no_files_and_changed_request_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);rows=[('id','unknown')]
            self.execute(root,rows,plan=True)
            self.assertFalse((root/'cache').exists());self.assertFalse((root/'out').exists())
            self.execute(root,rows)
            with self.assertRaisesRegex(ValueError,'different input'):
                self.execute(root,[('other','unknown')])


    def test_invalid_lengths_rejected_without_rounding(self):
        for value in (True,0,-1,1.5,'unknown'):
            with self.subTest(value=value), self.assertRaises(ValueError):
                m.record('c',value,'genomic_scaffold',{})

    def test_metadata_client_prohibits_download_and_dna_efetch(self):
        with tempfile.TemporaryDirectory() as tmp:
            client=m.MetadataClient(tmp,m._load('runtime_defaults.json'),m._load('source_releases.json'),'fixture@example.org')
            try:
                with self.assertRaises(RuntimeError):client.download('https://example.org/a.fna')
                with self.assertRaises(RuntimeError):client.text('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=X')
            finally:client.session.close()


    def test_mgnify_complete_index_multiple_occurrences_no_http(self):
        with tempfile.TemporaryDirectory() as tmp:
            sources=m._load('source_releases.json');release=sources['mgnify_bulk_mapping.py']['RELEASE']
            db=sqlite3.connect(Path(tmp)/('occurrences.'+release+'.sqlite'))
            db.executescript('CREATE TABLE searched(protein_id INTEGER);CREATE TABLE occurrences(occurrence_id INTEGER,protein_id INTEGER,payload TEXT);')
            db.execute('INSERT INTO searched VALUES(123)')
            for i in range(2):db.execute('INSERT INTO occurrences VALUES(?,?,?)',(i,123,json.dumps(dict(assembly_accession='ERZ'+str(i),contig_name='c',contig_length=1000+i))))
            db.commit();db.close();client=Mock()
            value=m.mgnify(['Mgnify_MGYP000000000123'],dict(cache=tmp),client,self.config(),sources)
            self.assertEqual(len(value['Mgnify_MGYP000000000123']['records']),2)
            self.assertTrue(value['Mgnify_MGYP000000000123']['complete']);client.json.assert_not_called()


if __name__=='__main__': unittest.main()
