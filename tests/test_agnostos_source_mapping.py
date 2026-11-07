"""Verify published-ID normalization and full-contig extraction without network."""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from agnostos_metadata import map_archive
from agnostos_source_contigs import checked_fasta,extract_records,choose_source
from nucleotide_common import direct_accessions,Unresolved


class AgnostosTests(unittest.TestCase):
    def test_metadata_exact_ids_preserve_hits_and_full_contig(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            protein='AGNOSTOS_tara_SAMPLE_c1_+_1_9_orf-1|-'
            (root/'proteins.tsv').write_text('protein_id\n'+protein+'\nAGNOSTOS_tara_MISSING\n')
            (root/'hits.tsv').write_text('qseqid\tsseqid\tmember_id\tmember_sequence\nquery\toriginal\t'+protein+'\tABC\n')
            table=gzip.compress(b'TARA\tSAMPLE\tSAMPLE_c1\ttara|SAMPLE_c1_+_1_9_orf-1|-\n')
            archive=root/'metadata.tar.gz'
            with tarfile.open(archive,'w:gz') as tar:
                member=tarfile.TarInfo('release/tara_metag_contig_genes.tsv.gz')
                member.size=len(table);tar.addfile(member,io.BytesIO(table))
            found=map_archive(root,archive,root/'proteins.tsv')
            self.assertEqual(set(found),{protein})
            with (root/'hits_with_source_mapping.tsv').open() as handle:
                hit=next(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual((hit['sseqid'],hit['member_sequence']),('original','ABC'))
            data=b'# assembly\nContigID\tSequence\nSAMPLE_c1\tACGTACGTACGT\n'
            assembly=root/'assembly.gz';assembly.write_bytes(gzip.compress(data))
            asset=dict(url='https://fixture/assembly',format='tara_tsv.gz',
                       uncompressed_md5=hashlib.md5(data).hexdigest())
            records=extract_records(assembly,asset,list(found.values()))
            self.assertEqual(records[protein]['sequence'],'ACGTACGTACGT')
            self.assertEqual(records[protein]['metadata_contig_id'],'SAMPLE_c1')
            asset['uncompressed_md5']='0'*32
            with self.assertRaisesRegex(ValueError,'MD5'):
                extract_records(assembly,asset,list(found.values()))

    def test_corrupt_exports_and_environmental_false_accessions(self):
        self.assertEqual(list(checked_fasta(io.StringIO('>x description > internal\nACGT\n'))),
                         [('x description > internal','ACGT')])
        for invalid in ['>empty\n','>x'+'a'*70000]:
            with self.assertRaises(ValueError):list(checked_fasta(io.StringIO(invalid)))
        class NoNetwork:
            def text(self,url):raise AssertionError('Environmental contig was sent to NCBI')
        with self.assertRaises(Unresolved):
            direct_accessions(NoNetwork(),'AGNOSTOS_tara_TARA_004_DCM_0.22-1.6_C22527357_1_+_1_174_orf-1|-','AA')
        with self.assertRaisesRegex(ValueError,'Original HMP assembly'):
            choose_source(NoNetwork(),[dict(source='HMP',sample_id='SRS018791')],{})


if __name__=='__main__':unittest.main()
