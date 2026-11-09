import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts/deepclust'))
from assembly_tblastn_batch import run
from assembly_tblastn import digest


class BatchSearchTests(unittest.TestCase):
    def test_reuse_merges_contigs_with_sample_scope_and_records_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); jobs = []
            for sample in ['sampleA', 'sampleB']:
                folder = root / sample; folder.mkdir()
                cache = folder / 'cache'; cache.mkdir(); (cache / 'database.json').write_text('{}')
                table = folder / 'alignments.tsv'; table.write_text('protein_id\tsseqid\nprotein\tcontig1\n')
                fasta = folder / 'full_matching_contigs.fna'; fasta.write_text('>contig1\nACGT\n')
                outputs = [dict(name=p.name, bytes=p.stat().st_size, sha256=digest(p)) for p in [table, fasta]]
                (folder / 'complete.json').write_text(json.dumps(dict(database_receipt_sha256=digest(cache / 'database.json'),
                    requested_proteins=1, proteins_with_candidates=1, outputs=outputs)))
                settings = dict(database_cache=str(cache), output=str(folder))
                jobs.append(dict(sample_id=sample, config=settings))
            failed = root / 'failed'; failed.mkdir(); (failed / 'config.json').write_text('{}')
            jobs.append(dict(sample_id='failed', config=dict(output=str(failed), database_cache='unused')))
            output = root / 'out'
            with contextlib.redirect_stdout(io.StringIO()):
                run(dict(output=str(output), sample_workers=2, jobs=jobs))
            result = json.loads((output / 'complete.json').read_text())
            self.assertFalse(result['success']); self.assertEqual(result['completed_samples'], 2)
            self.assertEqual(result['failed_samples'], 1)
            self.assertEqual((output / 'full_matching_contigs.fna').read_text(), '>sampleA|contig1\nACGT\n>sampleB|contig1\nACGT\n')


if __name__ == '__main__':
    unittest.main()
