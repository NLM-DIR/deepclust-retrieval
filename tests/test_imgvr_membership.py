import argparse
import gzip
import hashlib
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

SCRIPTS=Path(__file__).resolve().parents[1]/'scripts/deepclust'
from scripts.deepclust.providers.imgvr.count_imgvr_membership import build_index, count_membership, parse_header
from scripts.deepclust.providers.imgvr.img_vr_full_cache import select_files


class MembershipTests(unittest.TestCase):
    def test_exact_ids_collisions_legacy_and_one_to_many(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            headers=['>IMGVR_a|1|Ga123_999','>IMGVR_b|1|Ga123_999',
                     '>IMGVR_c|2|12345','>IMGVR_d|3|12345','>IMGVR_e|4|old_77']
            pq.write_table(pa.Table.from_pylist([parse_header(h) for h in headers]),root/'vr.parquet')
            ids=['Environmental_JGI_Aquatic_Ga123_999','Environmental_JGI_Aquatic_Ga123_999',
                 'Environmental_JGI_NON_Aquatic_12345','Environmental_JGI_old_77',
                 'NR_Ga123_999','Environmental_JGI_Ga123_998']
            pq.write_table(pa.table({'f0':ids}),root/'deep.parquet')
            con=duckdb.connect()
            result=count_membership(con,root/'deep.parquet',root/'vr.parquet',root/'out.parquet','f0')
            counts={x['evidence']:x for x in result['counts']}
            self.assertEqual(counts['exact_native_id']['unique_proteins'],1)
            self.assertEqual(counts['exact_native_id']['membership_rows'],4)
            self.assertEqual(counts['exact_native_id']['viral_sequences'],2)
            self.assertEqual(counts['ambiguous_taxon']['unique_proteins'],1)
            self.assertEqual(counts['legacy_candidate']['unique_proteins'],1)
            membership={x['membership_class']:x for x in result['membership_counts']}
            self.assertEqual(membership['exact_Ga_or_numeric_native_id']['unique_proteins'],2)
            self.assertEqual(membership['exact_Ga_or_numeric_native_id']['proteins_with_multiple_taxa'],1)
            self.assertEqual(membership['legacy_name_candidate']['unique_proteins'],1)
            con.close()

    def test_stored_zip_stream_checksum_and_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'out';out.mkdir()
            data=gzip.compress(b'>IMGVR_a|1|Ga1_123\nMAA\n>IMGVR_b|2|123\nMKK\n')
            path=root/'input.zip'
            with zipfile.ZipFile(path,'w') as archive:
                archive.writestr('manifest.csv','x,y\n',compress_type=zipfile.ZIP_DEFLATED)
                archive.writestr('folder/proteins.gz',data,compress_type=zipfile.ZIP_STORED)
            args=argparse.Namespace(protein_source=path,compressed_bytes=len(data),compressed_md5=hashlib.md5(data).hexdigest(),zip_member='proteins.gz',release='test',output=out,batch_rows=1,read_bytes=7,poll_seconds=.01,heartbeat_seconds=1,max_wait_hours=.01)
            receipt=build_index(args,lambda *a,**k:None)
            self.assertEqual(receipt['protein_headers'],2)
            self.assertEqual(build_index(args,lambda *a,**k:None),receipt)
            args.compressed_md5='0'*32
            with self.assertRaisesRegex(ValueError,'input changed'):build_index(args,lambda *a,**k:None)
            (out/'protein_index_ready.json').unlink()
            with self.assertRaisesRegex(ValueError,'MD5 mismatch'):build_index(args,lambda *a,**k:None)

    def test_no_fuzzy_header_parsing(self):
        with self.assertRaises(ValueError):parse_header('>Ga1_123')
        self.assertEqual(parse_header('>IMGVR_a|2|legacy_123')['kind'],'legacy')

    def test_concatenated_gzip_cannot_silently_drop_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'out';out.mkdir()
            data=gzip.compress(b'>IMGVR_a|1|Ga1_123\nMAA\n')+gzip.compress(b'>IMGVR_b|2|Ga2_456\nMKK\n')
            path=root/'input.gz';path.write_bytes(data)
            args=argparse.Namespace(protein_source=path,compressed_bytes=len(data),compressed_md5=hashlib.md5(data).hexdigest(),zip_member=None,release='test',output=out,batch_rows=1,read_bytes=7,poll_seconds=.01,heartbeat_seconds=1,max_wait_hours=.01)
            with self.assertRaisesRegex(ValueError,'concatenated'):build_index(args,lambda *a,**k:None)
            self.assertFalse((out/'protein_index_ready.json').exists())

    def test_release_source_must_have_identical_bytes(self):
        def file(fid,release,status,md5):
            return dict(_id=fid,file_name='dna.gz',file_size=10,md5sum=md5,file_status=status,metadata={'portal':{'display_location':[release]}})
        original=file('new','v4.1','BACKUP_COMPLETE','abc')
        alternate=file('old','v4','RESTORED','abc')
        inventory={'organisms':[dict(id='org',top_hit={'_id':'top'},files=[original,alternate])]}
        chosen=select_files(inventory,'v4.1',{'dna.gz':'nucleotide_gzip'})[0]
        self.assertTrue(chosen['identical_source']);self.assertEqual(chosen['source_file_id'],'old')
        alternate['md5sum']='wrong'
        with self.assertRaises(ValueError):select_files(inventory,'v4.1',{'dna.gz':'nucleotide_gzip'})


if __name__=='__main__':unittest.main()
