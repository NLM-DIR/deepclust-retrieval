"""Original source FASTA recovery must keep exact official aliases and whole records."""
import json
from pathlib import Path
import sys,tempfile,unittest
from scripts.deepclust.providers.img.recover_img_project_scaffolds import extract,metadata,run


class ProjectScaffoldRecoveryTests(unittest.TestCase):
    def test_exact_original_or_canonical_id_preserves_complete_records_and_offsets(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'source.fna';path.write_bytes(b'>unrequested\nAAAA\n>scaffold42 source description\nACGT\nNNAC\n>Ga1_99\nTTGG\n>scaffold420\nCCCC\n')
            entries=[dict(taxon='1',scaffold='Ga1_42',original_id='scaffold42',length=8),dict(taxon='1',scaffold='Ga1_99',original_id='scaffold99',length=4)]
            records=extract(path,entries)
            self.assertEqual(set(records),{'Ga1_42','Ga1_99'})
            self.assertEqual(records['Ga1_42']['sequence'],'ACGTNNAC')
            with path.open('rb') as f:
                for r in records.values():
                    f.seek(r['offset']);content=f.read(r['record_bytes'])
                    self.assertEqual(content.splitlines()[0][1:].decode(),r['source_header'])
            absent=extract(path,[dict(taxon='1',scaffold='Ga1_4',original_id='scaffold4',length=4)])
            self.assertFalse(absent,'Prefix/substring matches must never invent an official parent')

    def test_duplicate_or_partial_matching_source_record_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'source.fna';entries=[dict(taxon='1',scaffold='Ga1_42',original_id='scaffold42',length=8)]
            path.write_text('>scaffold42\nACGT\n')
            with self.assertRaisesRegex(ValueError,'full scaffold length'):extract(path,entries)
            path.write_text('>scaffold42\nACGTNNAC\n>Ga1_42\nACGTNNAC\n')
            with self.assertRaisesRegex(ValueError,'Duplicate'):extract(path,entries)


    def test_resume_rejects_changed_configuration_without_overwriting_request(self):
        with tempfile.TemporaryDirectory() as directory:
            cfg=dict(output=directory,projects=[],entries=[])
            path=Path(directory)/'request.json'
            original=json.dumps(dict(config=dict(cfg,entries=[dict(scaffold='original')]),source_sha256='old'))
            path.write_text(original)
            with self.assertRaisesRegex(ValueError,'configuration changed'):run(cfg)
            self.assertEqual(path.read_text(),original)
            self.assertFalse((Path(directory)/'resume_requests.jsonl').exists())


if __name__=='__main__':unittest.main()
