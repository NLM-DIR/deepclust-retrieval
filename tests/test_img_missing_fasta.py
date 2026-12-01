"""Explicit provider gaps are reported; valid DNA and resume remain lossless."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.img.img_scaffold_export import fasta_batch, ScaffoldSequences
from scripts.deepclust.providers.img.img_missing_fasta import load_report,publish_report,verified_entries
from scripts.deepclust.providers.img.download_img_scaffolds import download,read_export_result,fetch_isolated
from scripts.deepclust.providers.img.img_scaffold_export_worker import run as export_worker
from scripts.deepclust.common.nucleotide_common import Unresolved

MESSAGE='Fasta file not found.'
ENTRIES=[dict(taxon='1',scaffold='S0',length=4,selection='1 assembled S0',genome_name=''),dict(taxon='1',scaffold='S1',length=7,selection='1 assembled S1',genome_name='')]
MISSING=dict(taxon='1',scaffold='S1',length=7,reason='provider_fasta_file_not_found',provider_message=MESSAGE,source='https://example.org/main.cgi',checked_at='2026-11-11')
MIXED='>1 assembled S0\nACGT\n>1 assembled S1\n'+MESSAGE+'\n'
CONTROLS=dict(max_cart_scaffolds=25000,query=dict(section='ScaffoldCart',page='index'),selection_column='Select',selection_field='scaffold_oid',export_button='_section_ScaffoldCart_exportFasta',full_scaffold_option=['export_type','fna-scaffold'],max_export_scaffolds=10,missing_fasta_messages=[MESSAGE])


def config(root):
    source=root/'source.json';source.write_text(json.dumps({'img_scaffold_retrieval.py':{'queries':{'scaffold_cart':CONTROLS}}}))
    snapshot=root/'snapshot.json';snapshot.write_text(json.dumps(ENTRIES))
    return dict(output=str(root/'out'),snapshot=str(snapshot),source_settings=str(source),base_url='https://example.org/main.cgi',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0,retry_delays_seconds=[],download_workers=1,clear_downloaded_entries=False,selection_source='official_mapping',mapping_manifest={'path':str(snapshot),'sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest()},export_request_fields=[['section','ScaffoldCart'],['export_type','fna-scaffold'],['_section_ScaffoldCart_exportFasta','Export Data']],scaffold_cache_database=str(root/'shared.sqlite'),scaffold_cache_objects=str(root/'objects'),cache_timeout_seconds=1,skip_missing_fasta=True,missing_fasta_report=str(root/'global_missing.tsv'))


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


if __name__=='__main__':unittest.main()
