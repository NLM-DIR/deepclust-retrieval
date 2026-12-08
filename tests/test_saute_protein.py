import argparse
import importlib.util
import json
import os
from pathlib import Path
import random
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('saute_wrapper', REPO / 'scripts/deepclust/search/assemble_sra_protein.py')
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
