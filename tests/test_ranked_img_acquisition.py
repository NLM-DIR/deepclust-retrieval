"""Ranked batches reuse existing indexes and publish only verified source files."""
import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).parents[1] / 'scripts/deepclust'))
import acquire_ranked_img_projects as acquisition
from img_project_cache import ProjectCache


class Response:
    status_code = 200
    headers = {}
    def __init__(self, data=None, content=b''):
        self.data, self.content = data, content
    def json(self):
        return self.data
    def raise_for_status(self):
        pass
    def iter_content(self, _):
        yield self.content
    def __enter__(self):
        return self
    def __exit__(self, *_):
        pass


class RankedAcquisitionTests(unittest.TestCase):
    def test_batch_order_checksums_indexes_and_repeat_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cache = ProjectCache(root / 'cache')
            cache.db.close()
            token = root / 'token'
            token.write_text('fixture-token-not-a-credential')
            ranking = root / 'ranks.tsv'
            with ranking.open('w') as f:
                w = csv.writer(f, delimiter='\t')
                w.writerow(['rank', 'hit_project_label', 'protein_count', 'img_taxon_ids'])
                w.writerows([(1, 'Ga0000001', 12, '3300000001'), (2, 'Ga0000002', 10, '3300000002')])
            events, payloads = [], {}
            def get(url, **kwargs):
                if 'img_file_list' in url:
                    taxon = kwargs['params']['img_taxon_oid']
                    n = int(taxon[-1])
                    project = 'Ga%07d' % n
                    events.append(('inventory', n))
                    files = []
                    for role in ['fna', 'gff']:
                        identifier = '%d%s' % (n, role)
                        content = b'>contig\nACGT\n' if role == 'fna' else ('contig\tx\tCDS\t1\t3\t.\t+\t0\tID=gene%d\n' % n).encode()
                        payloads[identifier] = content
                        files.append(dict(_id=identifier, file_name='%d.assembled.%s' % (n, role),
                            file_size=len(content), md5sum=hashlib.md5(content).hexdigest(),
                            file_status='RESTORED', metadata={'img': {'analysis_project_id': project}}))
                    return Response({'next_page': False, 'organisms': [dict(id='organism%d' % n,
                        top_hit={'_id': 'top%d' % n}, files=files, file_total=len(files))]})
                return Response(content=payloads[url.rstrip('/').split('/')[-1]])
            original_index = ProjectCache.index_project
            def index(instance, project, *versions):
                original_index(instance, project, *versions)
                events.append(('indexed', int(project[-1])))
            argv = ['worker', '--cache', str(root / 'cache'), '--ranked-projects', str(ranking),
                    '--token-file', str(token), '--workdir', str(root / 'work'), '--start-rank', '1',
                    '--end-rank', '2', '--batch-size', '1', '--poll-seconds', '0.01',
                    '--retry-seconds', '0.01', '--max-wait-hours', '1', '--acquisition-mode', 'whole_project']
            with patch.object(sys, 'argv', argv), patch.object(acquisition.requests, 'get', side_effect=get), patch.object(ProjectCache, 'index_project', index), contextlib.redirect_stdout(io.StringIO()):
                acquisition.main()
            self.assertEqual(events, [('inventory', 1), ('indexed', 1), ('inventory', 2), ('indexed', 2)])
            state = json.loads((root / 'work/status.json').read_text())
            self.assertEqual(state['state'], 'complete')
            cache = ProjectCache(root / 'cache', readonly=True)
            self.assertEqual(cache.db.execute('SELECT count(*) FROM indexes WHERE status="complete"').fetchone()[0], 2)
            cache.db.close()
            with patch.object(sys, 'argv', argv), patch.object(acquisition.requests, 'get') as network, contextlib.redirect_stdout(io.StringIO()):
                acquisition.main()
            network.assert_not_called()
