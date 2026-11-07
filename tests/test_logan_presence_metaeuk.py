"""Presence checks must not imply original protein placement or download DNA."""
import csv
import gzip
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
import check_logan_accessions as logan
import metaeuk_source_contigs as metaeuk


class LoganPresenceTests(unittest.TestCase):
    def test_exact_run_presence_unknown_and_preserved_rows(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);catalogue=root/'catalogue.txt';catalogue.write_text(' PRE SRR1/\n PRE SRR10/\n PRE DRR3/\n')
            self.assertEqual(logan.scan_catalogue(catalogue,{'SRR1','SRR2','SRR100','DRR3'})[0],{'SRR1','DRR3'})
            self.assertEqual(logan.sra_runs('SRC_SRR123ABC_1'),[])
            inp=root/'hits.tsv';inp.write_text('member_id\tmember_sequence\tbitscore\nSRC_SRR1_1\tAAA\t50\nSRC_SRR1_2\tBBB\t40\nSRC_SRR2_1\tCCC\t30\nSRC_DRR3_1\tDDD\t20\nunknown\tEEE\t10\n')
            args=SimpleNamespace(blast=inp,accessions=None,protein_column='member_id',fields=None,headerless=False,
                                 output=root/'out',catalogue=catalogue,verify_http=True,workers=2,resume=False)
            def head(accession,kind):
                state='available' if accession=='SRR1' and kind=='contigs' else 'network_error' if accession=='DRR3' else 'not_found'
                return dict(accession=accession,kind=kind,status=state,bytes=123 if state=='available' else None,url='https://example.test/')
            with patch.object(logan,'object_head',side_effect=head) as request:summary=logan.run(args)
            self.assertEqual(request.call_count,6)
            self.assertEqual((summary['live_present_runs'],summary['live_not_found_runs'],summary['live_unknown_runs']),(1,1,1))
            self.assertEqual(summary['input_ids_with_live_available_run'],2)
            self.assertEqual(summary['assemblies_downloaded'],0)
            self.assertFalse(summary['protein_to_contig_mapping_attempted'])
            with (args.output/'proteins_to_logan.tsv').open() as h:rows=list(csv.DictReader(h,delimiter='\t'))
            self.assertEqual([r['member_sequence'] for r in rows],['AAA','BBB','CCC','DDD','EEE'])
            args.resume=True
            with patch.object(logan,'object_head',side_effect=AssertionError('Repeated completed HEAD check')):logan.run(args)

    def test_metaeuk_target_and_complete_original_scaffold(self):
        protein='MetaEuk_ERR1711966_60174_ERR868421_k119_802933_-|201|e|1|2|9'
        self.assertEqual(metaeuk.source_contig(protein),'ERR868421_k119_802933')
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);directory=root/'run/metaeuk';directory.mkdir(parents=True)
            (directory/'proteins.tsv').write_text('protein_id\tsequence\tpriority\n'+protein+'\tAAA\t1\n')
            (directory/'hits.tsv').write_text('member_id\tmember_sequence\tbitscore\n'+protein+'\tAAA\t40\n')
            source=root/'original.gz';source.write_bytes(gzip.compress(b'>ERR868421_k119_802933\nACGTACGTACGTACGT\n>other\nAAAA\n'))
            args=SimpleNamespace(root=root/'run',cache=root/'cache')
            with patch.object(metaeuk.ProjectCache,'fetch',return_value=('version',source,True)):metaeuk.run(args)
            fasta=(directory/'full_contigs.fna').read_text();self.assertIn('ACGTACGTACGTACGT',fasta)
            with (directory/'hits_with_nucleotides.tsv').open() as h:row=next(csv.DictReader(h,delimiter='\t'))
            self.assertEqual(row['member_sequence'],'AAA');self.assertEqual(row['metaeuk_length'],'16')


if __name__=='__main__':unittest.main()
