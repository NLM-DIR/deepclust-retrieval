import contextlib
import io
import json
from pathlib import Path
import sqlite3
import tarfile
import tempfile
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.agnostos import smags_metadata as s
from scripts.deepclust.providers.agnostos import agnostos_metadata as a
from scripts.deepclust.providers.agnostos import agnostos_source_contigs as c
from scripts.deepclust.retrieval import metadata_mapping as m


class SmagsMetadataTests(unittest.TestCase):
    def fixture(self, root, text):
        archive = root/'source.tar.gz'
        data = text.encode()
        with tarfile.open(archive, 'w:gz') as tar:
            member = tarfile.TarInfo('all.gff'); member.size = len(data)
            tar.addfile(member, io.BytesIO(data))
        config = dict(cache=str(root), index=str(root/'index.sqlite'), archive_url='https://example.org/all.tar.gz',
                      archive_bytes=archive.stat().st_size, archive_member='all.gff', gff_bytes=len(data),
                      contigs_url='https://example.org/Contigs/', batch_rows=50, sqlite_cache_kib=1024,
                      progress_seconds=60)
        return archive, config

    def build(self, archive, config):
        with patch('scripts.deepclust.providers.agnostos.agnostos_source_contigs.fetch', return_value=archive), \
                contextlib.redirect_stdout(io.StringIO()):
            s.build(config)

    def test_batch_exact_id_ambiguity_and_no_feature_length_inference(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); rows=[]; proteins=[]
            for i in range(1001):
                gene=f'mRNA.TARA_AON_82_MAG_00304_{i:012}.1.1'
                contig=f'TARA_AON_82_MAG_00304_{i:012}'
                rows.append(f'{contig}\tGmove\tmRNA\t20\t90\t.\t+\t.\tID={gene};\n')
                proteins.append('AGNOSTOS_'+gene+'_assembled_CDS')
            # One exact gene maps to a second contig: preserve both, never pick one.
            rows.append(rows[0].replace('_000000000000\t', '_999999999999\t', 1))
            rows.append(rows[0]) # repeated annotation should not duplicate a relationship
            archive,config=self.fixture(root,''.join(rows)); self.build(archive,config)
            result=s.lookup(proteins,config['index'])
            self.assertEqual(len(result),1001);self.assertEqual(len(result[proteins[0]]),2)
            self.assertEqual(sum(map(len,result.values())),1002)
            missing='AGNOSTOS_mRNA.TARA_AON_82_MAG_00304_888888888888.1.1_assembled_CDS'
            result=m.agnostos([proteins[0],missing],dict(smags_index=config['index']),None,
                dict(contact_email='fixture@example.org',mapping_only=dict(batch_size=50)),{})
            self.assertEqual(result[proteins[0]]['status'],'length_unresolved')
            self.assertTrue(all(r['nucleotide_length'] is None for r in result[proteins[0]]['records']))
            self.assertEqual(result[missing]['reason'],'exact_gene_id_absent_from_SMAGs_GFF')
            self.assertLess(len(list(root.iterdir())),10)
            # Reuse a finished index; no acquisition or replacement on a second run.
            with patch('scripts.deepclust.providers.agnostos.agnostos_source_contigs.fetch',side_effect=AssertionError):
                s.build(config)

    def test_completed_index_and_exact_identifier_required(self):
        self.assertIsNone(s.native_id('AGNOSTOS_mRNA.TARA_AON_82_MAG_00304_1.1.1_assembled_CDS_extra'))
        self.assertIsNone(s.native_id('SMAGs_TARA_AON_82_MAG_00304_1.1.1'))
        self.assertIsNone(s.parse_row('c\tGmove\tCDS\t1\t9\t.\t+\t.\tParent=x\n'))
        with self.assertRaisesRegex(ValueError,'missing ID'):
            s.parse_row('c\tGmove\tmRNA\t1\t9\t.\t+\t.\tParent=x\n')

    def test_failed_build_not_published_and_restart_uses_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            text='c\tGmove\tmRNA\t1\t9\t.\t+\t.\tID=x\n' * 3
            archive,config=self.fixture(root,text);config['batch_rows']=1
            original=s.parse_row;calls=[0]
            def interrupted(line):
                calls[0]+=1
                if calls[0]==3:raise RuntimeError('interrupted')
                return original(line)
            with patch.object(s,'parse_row',side_effect=interrupted),self.assertRaisesRegex(RuntimeError,'interrupted'):
                self.build(archive,config)
            self.assertFalse(Path(config['index']).exists())
            self.build(archive,config)
            receipt=json.loads(Path(config['index']+'.complete.json').read_text())
            self.assertEqual(receipt['input_mrna_rows'],3)
            self.assertEqual(receipt['unique_relationships'],1)

    def test_full_route_uses_gff_then_exact_complete_fasta_record(self):
        import csv
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); directory=root/'agnostos';directory.mkdir()
            gene='mRNA.TARA_AON_82_MAG_00304_000000004430.6.1'
            protein='AGNOSTOS_'+gene+'_assembled_CDS'
            contig='TARA_AON_82_MAG_00304_000000004430'
            text=f'{contig}\tGmove\tmRNA\t3\t8\t.\t-\t.\tID={gene};\n'
            archive,config=self.fixture(root,text);self.build(archive,config)
            (directory/'proteins.tsv').write_text('protein_id\n'+protein+'\n')
            with patch('sys.argv',['agnostos_metadata.py','--root',str(root),'--cache',str(root),
                                  '--smags-index',config['index']]), \
                    patch.object(a,'acquire',side_effect=AssertionError('Old archive must not be downloaded')), \
                    contextlib.redirect_stdout(io.StringIO()):
                a.main()
            with (directory/'bulk_source_mapping.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(rows[0]['mapping_status'],'mapped')
            client=SimpleNamespace(text=lambda _: '<a href="TARA_AON_82_MAG_00304.fa">assembly</a>')
            asset=c.choose_source(client,rows,{})
            self.assertTrue(asset['url'].endswith('/Contigs/TARA_AON_82_MAG_00304.fa'))
            fasta=root/'assembly.fa';fasta.write_text('>'+contig+'\nACGTACGTACGTACGT\n')
            found=c.extract_records(fasta,asset,rows)
            self.assertEqual(found[protein]['sequence'],'ACGTACGTACGTACGT')
            self.assertEqual(found[protein]['sequence_kind'],'full_source_assembly_contig')
            self.assertEqual(found[protein]['evidence'],'SMAGs_v1_exact_GFF_mRNA_ID')
            cache=root/'sequences.sqlite'
            db=sqlite3.connect(cache)
            db.executescript('CREATE TABLE sequences(digest TEXT,length INTEGER);'
                             'CREATE TABLE mappings(provider TEXT,protein TEXT,digest TEXT,kind TEXT,evidence TEXT);')
            db.execute('INSERT INTO sequences VALUES (?,?)',('fixture',16))
            db.execute('INSERT INTO mappings VALUES (?,?,?,?,?)',('agnostos',protein,'fixture',
                       'full_source_assembly_contig',json.dumps(found[protein])))
            db.commit();db.close()
            result=m.agnostos([protein],dict(smags_index=config['index'],sequence_cache=str(cache)),None,
                             dict(contact_email='fixture@example.org',mapping_only=dict(batch_size=50)),{})
            self.assertEqual(result[protein]['status'],'mapped')
            self.assertEqual(result[protein]['records'][0]['nucleotide_length'],16)
            # Shortened header variants must never be used for this source.
            fasta.write_text('>000000004430\nACGTACGTACGTACGT\n')
            self.assertEqual(c.extract_records(fasta,asset,rows),{})


if __name__=='__main__':
    unittest.main()
