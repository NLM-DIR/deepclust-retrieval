import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.mgnify.index_mgnify_legacy_headers import parse_header,split_headers,ingest,lookup
from scripts.deepclust.providers.mgnify.recover_mgnify_legacy_cached import recover,select_contig,translation
from scripts.deepclust.common.nucleotide_common import Client,make_catalogue_index


HEADER='>ERZ1.8_1 # 4 # 12 # 1 # ID=9_1;partial=00;start_type=ATG'


class HeaderIndexTests(unittest.TestCase):
    def test_parse_native_ids_and_coordinates_without_assuming_sequence_order(self):
        location=parse_header(HEADER)
        self.assertEqual(location['legacy_contig_id'],'ERZ1.8');self.assertEqual(location['caller_sequence_number'],9)
        self.assertEqual((location['start'],location['end'],location['strand']),(4,12,1))
        self.assertEqual(parse_header('>ERZ1.scaffold_with_underscores_4_12_-')['legacy_contig_id'],'ERZ1.scaffold_with_underscores')
        self.assertEqual(len(split_headers(HEADER+',>'+HEADER[1:])),2)
        with self.assertRaises(ValueError):split_headers(HEADER+';>'+HEADER[1:])
        with self.assertRaises(ValueError):parse_header(HEADER.replace('ID=9_1','ID=9_2'))

    def test_verified_ingest_preserves_duplicates_and_does_not_claim_unparsed_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);archive=root/'source.gz';ids=root/'ids';ids.write_text('7\n8\n9\n')
            body='MGYP000000000007\t'+HEADER+',>'+HEADER[1:]+'\nMGYP000000000008\t>unknown\n'
            with gzip.open(archive,'wt') as f:f.write(body)
            matches=root/'matches';matches.write_text(body)
            source=dict(name='source.gz',url='https://fixture/source',bytes=archive.stat().st_size,md5=hashlib.md5(archive.read_bytes()).hexdigest())
            scan=root/'scan.json';scan_data=dict(source=source,release='fixture',cached_path=str(archive),scan=dict(input_bytes=source['bytes'],requested_ids=3,matched_rows=2),ids_sha256=hashlib.sha256(ids.read_bytes()).hexdigest());scan.write_text(json.dumps(scan_data))
            validated=root/'archive.json';validated.write_text(json.dumps(dict(source=dict(md5=source['md5'],source=dict(url=source['url'],bytes=source['bytes'])),path=str(archive),sha256=hashlib.sha256(archive.read_bytes()).hexdigest())))
            cache=root/'index';result=ingest(scan,matches,ids,validated,cache)
            self.assertEqual((result['parsed_observations'],result['distinct_locations'],result['unparsed_observations']),(2,1,1))
            self.assertEqual(ingest(scan,matches,ids,validated,cache)['build'],result['build'])
            good=lookup(cache,'MGYP000000000007','fixture',[source]);self.assertTrue(good['complete']);self.assertEqual(len(good['locations']),1)
            bad=lookup(cache,'MGYP000000000008','fixture',[source]);self.assertTrue(bad['source_scans_complete']);self.assertFalse(bad['complete'])
            future_source=dict(source,name='another.gz');self.assertFalse(lookup(cache,'MGYP000000000007','fixture',[source,future_source])['complete'])
            ids.write_text('7\n')
            with self.assertRaisesRegex(ValueError,'ID request differs'):ingest(scan,matches,ids,validated,cache)

    def test_cached_parent_is_full_sequence_and_alias_must_be_unambiguous(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.fna';source.write_text('>ERZ1.8-NODE original\nCCCATGAAATAAGGG\n>ERZ1.9-NODE\nCCCATGAAATAAGGG\n')
            client=Client(root);fasta,index=make_catalogue_index(client,source.as_uri(),False);index.close();client.session.close()
            location=parse_header(HEADER);location['release']='fixture'
            entries={'ERZ1':[dict(fasta=str(fasta),analysis='MGYA1',pipeline='4.1',source_url='fixture')]}
            records,errors=recover(location,'MK',entries,dict(genetic_code=11,require_translation=True,alias_delimiters=['-']),validate_translation=True)
            self.assertEqual(len(records),1);self.assertEqual(records[0]['sequence'],'CCCATGAAATAAGGG');self.assertTrue(records[0]['translation']['matches'])
            with patch('scripts.deepclust.providers.mgnify.recover_mgnify_legacy_cached.translation',side_effect=AssertionError('Unrequested translation')):
                unchecked,_=recover(location,'DIFFERENT',entries,dict(alias_delimiters=['-']))
            self.assertEqual(unchecked[0]['translation'],dict(status='not_requested'))
            self.assertEqual(unchecked[0]['sequence'],'CCCATGAAATAAGGG')
            missing=dict(location,legacy_contig_id='ERZ1.80',caller_sequence_number=9)
            self.assertEqual(recover(missing,'MK',entries,dict(genetic_code=11,require_translation=True,alias_delimiters=['-']),validate_translation=True)[0],[])
            with sqlite3.connect(str(fasta)+'.index.sqlite') as db:
                db.execute('INSERT INTO records VALUES (?,?,?,?)',('ERZ1.8-other',0,1,1));db.commit()
                self.assertEqual(select_contig(db,'ERZ1.8',['-']),(None,'ambiguous_contig_alias'))

    def test_reverse_strand_and_alternative_initiator_validation(self):
        location=parse_header(HEADER.replace('# 1 # ID=','# -1 # ID='))
        self.assertTrue(translation(location,'CCCTTATTTCATGGG','MK',11)['matches'])
        location=parse_header(HEADER.replace('start_type=ATG','start_type=GTG'))
        self.assertTrue(translation(location,'CCCGTGAAATAAGGG','MK',11)['matches'])
        self.assertFalse(translation(location,'CCCGTGAAATAAGGG','MA',11)['matches'])


if __name__=='__main__':unittest.main()
