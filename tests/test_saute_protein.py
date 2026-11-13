import argparse
import importlib.util
import json
import os
from pathlib import Path
import random
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('saute_wrapper', REPO / 'assemble_sra_protein.py')
wrapper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wrapper)


class SauteTests(unittest.TestCase):
    def fixture(self, root, binary):
        target = root / 'query.faa'
        target.write_text('>fixture\nMPEPTIDE\n')
        config = json.loads((REPO / 'config/saute-protein.example.json').read_text())
        config.update(saute_prot=str(binary), cores=1, estimated_kmers=1)
        settings = root / 'config.json'
        settings.write_text(json.dumps(config))
        return argparse.Namespace(protein_fasta=str(target), sra_accession='ERR123456',
                                  genetic_code=11, config=str(settings), output=str(root / 'out'),
                                  reads=None, interleaved=False)

    def fake_binary(self, root, fail=False):
        binary = root / 'saute_prot'
        binary.write_text('#!/usr/bin/env python3\nimport sys,pathlib\n'
                          'if "--help" in sys.argv:\n'
                          ' print("--sra_run --reads --word\\n  11 Bacterial Code");sys.exit(0)\n'
                          'if "--version" in sys.argv: print("saute_prot fixture");sys.exit(0)\n'
                          + ('sys.exit(7)\n' if fail else
                             'for option,content in [("--gfa","H\\tVN:Z:1.0\\n"),'
                             '("--all_variants",">candidate\\nACGT\\n"),'
                             '("--selected_variants",">candidate\\nACGT\\n")]:\n'
                             ' pathlib.Path(sys.argv[sys.argv.index(option)+1]).write_text(content)\n'))
        binary.chmod(0o755)
        return binary

    def test_plan_provenance_success_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.fixture(root, self.fake_binary(root))
            plan = wrapper.prepare(args)
            self.assertFalse(Path(args.output).exists())
            self.assertIn('--sra_run', plan['command'])
            self.assertIn('--extend_ends', plan['command'])
            self.assertEqual(plan['genetic_code'], 11)
            result = wrapper.run(plan)
            self.assertEqual(result['status'], 'assembled_candidates')
            self.assertEqual(result['outputs']['selected_variants.fna']['fasta']['total_residues'], 4)
            self.assertEqual((Path(args.output) / 'targets.faa').read_bytes(), Path(args.protein_fasta).read_bytes())
            with self.assertRaises(FileExistsError):
                wrapper.run(plan)

    def test_failures_and_invalid_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.fixture(root, self.fake_binary(root, fail=True))
            with self.assertRaises(RuntimeError):
                wrapper.run(wrapper.prepare(args))
            summary = json.loads((Path(args.output) / 'summary.json').read_text())
            self.assertEqual(summary['status'], 'failed')
            self.assertEqual(summary['returncode'], 7)
            args.genetic_code = 999
            with self.assertRaises(ValueError):
                wrapper.prepare(args)
            args.genetic_code = 11
            cfg = json.loads(Path(args.config).read_text())
            cfg['additional_args'] = ['--targets=wrong.faa']
            Path(args.config).write_text(json.dumps(cfg))
            with self.assertRaises(ValueError):
                wrapper.prepare(args)

    @unittest.skipUnless(os.environ.get('SAUTE_PROT_BINARY'), 'Set SAUTE_PROT_BINARY for synthetic assembly integration test')
    def test_real_binary_assembles_synthetic_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.fixture(root, os.environ['SAUTE_PROT_BINARY'])
            rng = random.Random(73)
            codons = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                              ['GCT','TGT','GAT','GAA','TTT','GGT','CAT','ATT','AAA','CTG',
                               'ATG','AAT','CCT','CAA','CGT','TCT','ACT','GTT','TGG','TAT']))
            protein = ''.join(rng.choice(list(codons)) for _ in range(250))
            gene = ''.join(codons[aa] for aa in protein)
            dna = ''.join(rng.choice('ACGT') for _ in range(300)) + gene + ''.join(rng.choice('ACGT') for _ in range(300))
            Path(args.protein_fasta).write_text('>synthetic_target\n' + protein + '\n')
            reads = root / 'synthetic_reads.fna'
            with reads.open('w') as handle:
                for offset in range(0, len(dna) - 149, 3):
                    for repeat in range(3):
                        handle.write(f'>r{offset}_{repeat}\n{dna[offset:offset+150]}\n')
            args.reads = [str(reads)]
            cfg = json.loads(Path(args.config).read_text())
            cfg['additional_args'] = ['--vector_percent', '1', '--kmer', '45', '--secondary_kmer', '21']
            Path(args.config).write_text(json.dumps(cfg))
            result = wrapper.run(wrapper.prepare(args))
            self.assertEqual(result['status'], 'assembled_candidates')
            self.assertGreater(result['outputs']['selected_variants.fna']['fasta']['maximum_length'], len(gene))
            sequence = ''.join(line.strip() for line in (Path(args.output) / 'selected_variants.fna').read_text().splitlines() if not line.startswith('>'))
            reverse = gene.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
            self.assertTrue(gene in sequence or reverse in sequence)


if __name__ == '__main__':
    unittest.main()
