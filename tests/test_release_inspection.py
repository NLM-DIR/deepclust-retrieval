import hashlib
import gzip
import io
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from inspect_release_cache import inspect


POLICY = dict(nucleotide_patterns=['*.fna'], metadata_patterns=['*.tsv'],
              script_patterns=['*.py'], documented_protein_files=['protein.fasta.gz'],
              documented_analysis_archives=['proteins.tar.gz'],
              probe_bytes=64, copy_bytes=128, remove_owned_raw=True, header_compression_level=1)


class InspectionTests(unittest.TestCase):
    def archive(self, folder, name, members):
        source = folder/name
        with tarfile.open(source, 'w:gz') as archive:
            for path, data in members:
                entry = tarfile.TarInfo(path); entry.size = len(data)
                archive.addfile(entry, io.BytesIO(data))
        return dict(path=str(source), owned=True, sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                    file=dict(id=1, name=name))

    def test_metadata_and_full_nucleotide_survive_analysis_removal(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            download = self.archive(root, 'proteins.tar.gz', [('data/map.tsv', b'a\tb\n'),
                ('data/full.fna', b'>contig\nAAACGTACGTTT\n'), ('run.py', b'raise Exception()'), ('profile.hmm', b'profile')])
            result = inspect(download, POLICY, root/'retained', root)
            self.assertTrue(result['raw_removed'])
            self.assertFalse(Path(download['path']).exists())
            self.assertEqual({r['disposition'] for r in result['retained']}, {'metadata', 'nucleotide'})
            nucleotide = next(r for r in result['retained'] if r['disposition'] == 'nucleotide')
            self.assertEqual(nucleotide['nucleotide_validation']['bases'], 12)
            self.assertEqual(Path(nucleotide['path']).read_bytes(), b'>contig\nAAACGTACGTTT\n')
            self.assertFalse(list((root/'retained').rglob('*.py')))

    def test_unknown_assets_external_cache_and_traversal_are_not_deleted(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            download = self.archive(root, 'ecological.tar.gz', [('unknown.bin', b'opaque')])
            result = inspect(download, POLICY, root/'out', root)
            self.assertEqual(result['needs_review'], ['unknown.bin'])
            self.assertTrue(Path(download['path']).exists())
            download = self.archive(root, 'proteins.tar.gz', [('metadata.tsv', b'a\tb\n')])
            download['owned'] = False
            self.assertFalse(inspect(download, POLICY, root/'out2', root)['raw_removed'])
            self.assertTrue(Path(download['path']).exists())
            download = self.archive(root, 'bad.tar.gz', [('../escape.tsv', b'a\tb')])
            with self.assertRaisesRegex(ValueError, 'Unsafe archive member'):
                inspect(download, POLICY, root/'out3', root)
            self.assertTrue(Path(download['path']).exists())
            self.assertFalse((root/'escape.tsv').exists())

    def test_keep_protein_headers_without_amino_acid_sequences(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            download = self.archive(root, 'proteins.tar.gz', [('sequences.faa', b'>gene1 original\nMPEPTIDE\n>gene2\nMKK\n')])
            result = inspect(download, dict(POLICY, protein_fasta_patterns=['*.faa']), root/'retained', root)
            self.assertTrue(result['raw_removed'])
            record = result['retained'][0]
            with gzip.open(record['path'], 'rt') as handle:
                self.assertEqual(handle.read(), '>gene1 original\n>gene2\n')
            self.assertEqual(record['protein_headers'], 2)
            self.assertEqual(record['bytes'], Path(record['path']).stat().st_size)

    def test_inventory_is_durable_before_raw_source_is_removed(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            download = self.archive(root, 'proteins.tar.gz', [('map.tsv', b'a\tb\n')])
            unlink = Path.unlink
            def verify(path, *args, **kwargs):
                if path == Path(download['path']):
                    checkpoint = root/'objects/1/inspection.complete.json'
                    self.assertTrue(checkpoint.exists())
                return unlink(path, *args, **kwargs)
            with patch.object(Path, 'unlink', verify):
                self.assertTrue(inspect(download, POLICY, root/'retained', root)['raw_removed'])


if __name__ == '__main__':
    unittest.main()
