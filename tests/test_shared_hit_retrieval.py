import sys
import tempfile
import json
import unittest
from pathlib import Path

from scripts.deepclust.audit.audit_shared_hit_retrieval import summarize, refresh_img_cache
from scripts.deepclust.providers.img.img_mapping_cache import MappingCache
from scripts.deepclust.providers.img.img_contig_cache import ContigCache


class SharedRetrievalTests(unittest.TestCase):
    def test_shared_scaffold_is_counted_once_but_both_proteins_are_recovered(self):
        record=dict(id='contig',sha256='checksum',kind='full')
        observations={p:dict(status='downloaded',reason='',records=[record]) for p in ['p1','p2']}
        result=summarize(set(observations),observations,{'full'},{'read'})
        self.assertEqual(result['proteins_with_full_record'],2)
        self.assertEqual(result['unique_full_records'],1)
        self.assertEqual(result['max_proteins_per_record'],2)

    def test_reads_do_not_satisfy_full_contig_retrieval_and_outside_scope_is_excluded(self):
        observations={'read':dict(status='downloaded',reason='',records=[dict(id='r',sha256='x',kind='read')]),
                      'missing':dict(status='unresolved',reason='metadata absent',records=[]),
                      'outside':dict(status='downloaded',reason='',records=[dict(id='c',sha256='y',kind='full')])}
        result=summarize({'read','missing'},observations,{'full'},{'read'})
        self.assertEqual(result['selected_proteins'],2)
        self.assertEqual(result['proteins_with_any_nucleotide'],1)
        self.assertEqual(result['proteins_with_full_record'],0)
        self.assertEqual(result['proteins_without_full_record'],2)
        self.assertEqual(result['unique_reads'],1)
        self.assertEqual(result['unresolved_reasons'],{'metadata absent':1})

    def test_shared_cache_requires_verified_mapping_and_checked_sequence(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);mapping=MappingCache(root/'mapping.sqlite',10)
            seq=ContigCache(root/'sequences.sqlite',root/'objects',10)
            for protein,quality,contig in [('found','verified','scaffold'),('candidate','candidate','scaffold'),('absent','verified','missing')]:
                mapping.observe('IMG',protein,protein,'123',contig,4,'original_scaffold','','verified' if quality=='verified' else quality,{})
            seq.put('123','scaffold',4,'ACGT','fixture');mapping.close();seq.close()
            cfg=dict(mapping_database=str(root/'mapping.sqlite'),sequence_database=str(root/'sequences.sqlite'))
            observations={p:dict(status='unresolved',reason='old missing',records=[]) for p in ['found','candidate','absent']}
            result=refresh_img_cache(set(observations),observations,cfg)
            self.assertEqual(result['newly_recovered_proteins'],['found'])
            self.assertEqual(observations['found']['records'][0]['id'],'123|scaffold')
            self.assertEqual(observations['candidate']['records'],[])
            self.assertEqual(observations['absent']['records'],[])
            next((root/'objects').iterdir()).write_text('corrupt')
            observations['found']=dict(status='unresolved',reason='old missing',records=[])
            with self.assertRaisesRegex(ValueError,'checksum mismatch'):
                refresh_img_cache({'found'},observations,cfg)


if __name__=='__main__':unittest.main()
