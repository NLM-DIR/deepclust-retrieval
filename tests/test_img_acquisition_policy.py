"""Single-hit IMG requests must not trigger complete project file downloads."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts/deepclust'
from scripts.deepclust.providers.img.img_project_cache import ProjectCache


class ImgAcquisitionPolicyTests(unittest.TestCase):
    def test_full_remote_project_files_blocked_before_network(self):
        with tempfile.TemporaryDirectory() as directory:
            cache = ProjectCache(Path(directory) / 'cache')
            project = cache.project('Ga0000001', '3300000001')
            with patch('scripts.deepclust.providers.img.img_project_cache.requests.get') as get:
                for role in ('bundle', 'nucleotide', 'gff'):
                    with self.assertRaisesRegex(ValueError, 'disabled'):
                        cache.fetch(project, role, 'https://files-download.jgi.doe.gov/download_files/fixture/',
                                    'project.' + role, role)
            get.assert_not_called()
            cache.db.close()

    def test_existing_cached_project_data_reused_without_network(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cache = ProjectCache(root / 'cache'); project = cache.project('Ga0000001')
            source = root / 'fixture.fna'; source.write_text('>contig\nACGT\n')
            cache.fetch(project, 'same_file', source.as_uri(), source.name, 'nucleotide', source.stat().st_size)
            with patch('scripts.deepclust.providers.img.img_project_cache.requests.get') as get:
                _, _, reused = cache.fetch(project, 'same_file', 'https://files-download.jgi.doe.gov/download_files/fixture/',
                                           source.name, 'nucleotide', source.stat().st_size)
            self.assertTrue(reused)
            get.assert_not_called()
            cache.db.close()

    def test_old_restoration_command_is_blocked_before_queue_or_token_access(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / 'uncreated_queue'
            for command in ('restore', 'download'):
                result = subprocess.run([sys.executable, str(SCRIPTS/'providers/img/manage_img_restoration.py'),
                                         command, '--root', str(root)], capture_output=True, text=True)
                self.assertEqual(result.returncode, 2)
                self.assertIn('scaffold_only', result.stderr)
                self.assertFalse(root.exists())


if __name__ == '__main__':
    unittest.main()
