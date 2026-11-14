"""Bounded HTTP concurrency and independent mapping sessions."""
import csv
import hashlib
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

from scripts.deepclust.providers.img.img_parallel_mapping import ParallelMapper
from scripts.deepclust.common.nucleotide_common import Unresolved


class ParallelMappingTests(unittest.TestCase):
    def test_error_stops_mapper_without_retry(self):
        calls=[]
        class Web:
            def __init__(self,*args):self.base_url='https://example.org/img'
            def request(self,*args):
                calls.append(1)
                raise Unresolved('network_error', 'Simulated failed request')
        cfg=dict(base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0)
        mapper=ParallelMapper(cfg,dict(metagenome_gene_query={}),1)
        try:
            with patch('scripts.deepclust.providers.img.img_parallel_mapping.ImgWeb',Web):
                with self.assertRaises(Unresolved):mapper.map_rows([dict(native='G',taxon='1')])
                with self.assertRaises(RuntimeError):mapper.map_rows([dict(native='G',taxon='1')])
                self.assertEqual(calls,[1])
        finally:mapper.close()

    def test_mapping_sessions_are_independent_and_concurrency_is_bounded(self):
        barrier=threading.Barrier(3)
        sessions=[]
        class Web:
            def __init__(self,*args):
                self.base_url='https://example.org/img';sessions.append(self)
            def request(self,*args):
                barrier.wait(timeout=5)
                return '',self.base_url
        cfg=dict(base_url='https://example.org/img',cookie_file='/unused',timeout=[1,1],max_hops=1,request_interval=0)
        mapper=ParallelMapper(cfg,dict(metagenome_gene_query={}),3)
        try:
            with patch('scripts.deepclust.providers.img.img_parallel_mapping.ImgWeb',Web),patch('scripts.deepclust.providers.img.img_parallel_mapping.Page'),patch('scripts.deepclust.providers.img.img_parallel_mapping.check_gene_identity'),patch('scripts.deepclust.providers.img.img_parallel_mapping.scaffold_links',return_value=[dict(scaffold='S',length=10)]):
                result=mapper.map_rows([dict(native='G'+str(i),taxon='1') for i in range(3)])
                self.assertEqual(len(result),3)
                self.assertEqual(len({id(x) for x in sessions}),3)
                with self.assertRaises(ValueError):mapper.map_rows([{}]*4)
        finally:mapper.close()



if __name__=='__main__':unittest.main()
