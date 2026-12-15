"""DeepClust tools must not silently select a personal run, protein, or cache."""
import ast
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS=Path(__file__).resolve().parents[1]/'scripts/deepclust'
from scripts.deepclust.common.script_config import ArgumentParser,default_value,source_setting


class ConfigurationTests(unittest.TestCase):
    def test_missing_job_arguments_fail_before_work(self):
        with tempfile.TemporaryDirectory() as temp:
            output=Path(temp)/'output'
            result=subprocess.run([sys.executable,str(SCRIPTS/'providers/logan/merc_logan_tblastn.py'),'--output',str(output)],capture_output=True,text=True)
            self.assertEqual(result.returncode,2)
            self.assertIn('--protein-id',result.stderr)
            self.assertIn('--proteins-tsv',result.stderr)
            self.assertNotIn('--cache',result.stderr)
            self.assertFalse(output.exists())

    def test_external_defaults_override_and_cli_precedence(self):
        with tempfile.TemporaryDirectory() as temp:
            config=Path(temp)/'defaults.json';config.write_text(json.dumps({'check_logan_accessions.py':{'workers':3}}))
            parser=ArgumentParser(source_id='check_logan_accessions.py')
            parser.add_argument('--workers',type=int,default=default_value('check_logan_accessions.py','workers'))
            self.assertEqual(parser.parse_args(['--defaults-file',str(config)]).workers,3)
            self.assertEqual(parser.parse_args(['--defaults-file',str(config),'--workers','7']).workers,7)

    def test_source_override_merges_with_pinned_release(self):
        with tempfile.TemporaryDirectory() as temp:
            config=Path(temp)/'sources.json';config.write_text(json.dumps({'metaeuk_source_contigs.py':{'BASE':'https://example.test/release/'}}))
            with patch.object(sys,'argv',['tool','--sources-file',str(config)]):
                self.assertEqual(source_setting('metaeuk_source_contigs.py','BASE'),'https://example.test/release/')
                self.assertEqual(source_setting('metaeuk_source_contigs.py','SIZE'),3540601826)

    def test_all_scripts_have_no_personal_paths_or_literal_cli_defaults(self):
        for script in SCRIPTS.glob('*.py'):
            with self.subTest(script=script.name):
                source=script.read_text();self.assertNotIn('/'+'netmnt/',source);self.assertNotIn(str(Path.home()),source)
                self.assertNotIn('XPO98011',source);self.assertNotIn('MERC_ERR1712091',source)
                for node in ast.walk(ast.parse(source)):
                    if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='add_argument':
                        for keyword in node.keywords:
                            if keyword.arg=='default':
                                self.assertIsInstance(keyword.value,ast.Call)
                                self.assertIsInstance(keyword.value.func,ast.Name)
                                self.assertIn(keyword.value.func.id,{'default_value','source_setting'})


if __name__=='__main__':unittest.main()
