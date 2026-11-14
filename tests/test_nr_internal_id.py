"""Internal NR retrieval must preserve historical links and exact full records."""
from pathlib import Path
import sys,tempfile,unittest,json
from types import SimpleNamespace
from unittest.mock import patch
from scripts.deepclust.providers.ncbi.nr_internal_id import make_query,parse_rows,parse_full_record,cached_record

class InternalIDTests(unittest.TestCase):
    def test_query_pins_version_and_preserves_all_relationship_states(self):
        sql=make_query(['WP_123456.2'])
        self.assertIn("p.OSLT='WP_123456' and pg.sequence_version=2",sql)
        self.assertNotIn('n.state=',sql)
        with self.assertRaises(ValueError):make_query(["WP_123456.1'; drop table X"])
        rows=parse_rows('WP_123456|2|100|200|NZ_AB123456|1|12|0|Nov 1 2026|SAMN1|\nWP_123456|2|100|201|NZ_AB123457|1|18|2|Nov 2 2026|SAMN1|\n')
        self.assertEqual([r['link_state'] for r in rows],[0,2])
        self.assertEqual(rows[0]['protein_accession'],'WP_123456.2')
        with self.assertRaises(ValueError):parse_rows('Msg 200, query failed')

    def test_full_record_must_match_accession_version_and_length(self):
        self.assertEqual(parse_full_record('>NZ_AB123456.1 original full contig\nACGTACGTACGT\n','NZ_AB123456.1',12)[1],'ACGTACGTACGT')
        for accession,length in [('NZ_AB123456.2',12),('NZ_AB123456.1',8)]:
            with self.assertRaises(ValueError):parse_full_record('>NZ_AB123456.1\nACGTACGTACGT\n',accession,length)
        with self.assertRaises(ValueError):parse_full_record('>NZ_AB123456.1\nACGT\n>other\nACGT\n','NZ_AB123456.1',4)

    def test_validated_cache_reused_without_fetch_and_tampering_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            args=SimpleNamespace(cache=Path(directory),fetcher=Path('/fixture/fetcher'),fetcher_config=Path('/fixture/config'),server='fixture',fetch_timeout=10)
            row=dict(nucleotide_accession='NZ_AB123456.1',nucleotide_length=12,protein_gi='100',nucleotide_gi='200')
            def fetch(cmd,**kwargs):
                Path(cmd[cmd.index('-o')+1]).write_text('>NZ_AB123456.1 full contig\nACGTACGTACGT\n')
                return SimpleNamespace(returncode=0,stderr='')
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=fetch) as run:
                result=cached_record(args,row)
                self.assertEqual(result['sequence'],'ACGTACGTACGT')
                self.assertEqual(cached_record(args,row)['sequence'],result['sequence'])
                self.assertEqual(run.call_count,1)
            (args.cache/'nucleotides/NZ_AB123456.1.fna').write_text('>NZ_AB123456.1\nACGTACGTACGA\n')
            with self.assertRaises(ValueError):cached_record(args,row)


class InternalPublicFallbackTests(unittest.TestCase):
    def args(self,root):
        return SimpleNamespace(cache=root,public_cache=root/'public',fetcher=Path('/fixture/fetcher'),
            fetcher_config=Path('/fixture/config'),server='fixture',fetch_timeout=10)

    def row(self,accession='NZ_AB123456.1'):
        return dict(nucleotide_accession=accession,nucleotide_length=12,protein_gi='100',nucleotide_gi='200')

    def public_mapping(self):
        return dict(nucleotide_accession='NZ_AB123456.1',evidence='NCBI_single_accession_IPG_group',ipg_url='https://example.test/ipg')

    def test_union_keeps_internal_only_public_only_and_shared_links(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein
        module='scripts.deepclust.providers.ncbi.nr_internal_id.'
        public=[self.public_mapping(),dict(self.public_mapping(),nucleotide_accession='NZ_AB123458.1')]
        internal=[dict(self.row(),link_state=2),self.row('NZ_AB123457.1')]
        with tempfile.TemporaryDirectory() as directory:
            def record(args,row,client):
                return dict(nucleotide_id=row['nucleotide_accession'],sequence='ACGT',retrieval_method='fixture')
            with patch(module+'map_nr_public',return_value=public) as mapping,patch(module+'cached_record',side_effect=record) as fetch:
                result=resolve_protein(self.args(Path(directory)),'WP_123456.1','MAKK',internal)
        mapping.assert_called_once()
        self.assertEqual(fetch.call_count,3)
        self.assertEqual(result['status'],'downloaded')
        self.assertEqual([x['method'] for x in result['mapping_attempts']],['public_mapping','internal_mapping'])
        shared=next(r for r in result['records'] if r['nucleotide_id']=='NZ_AB123456.1')
        self.assertEqual(len(shared['mapping_records']),2)
        self.assertEqual(shared['mapping_records'][0]['link_state'],2)
        self.assertEqual(shared['mapping_methods'],['internal_NucWPLinks','public_official_protein_links'])

    def test_ipg_error_preserves_internal_links_but_marks_incomplete(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein
        module='scripts.deepclust.providers.ncbi.nr_internal_id.'
        with tempfile.TemporaryDirectory() as directory:
            with patch(module+'map_nr_public',side_effect=ConnectionError('IPG unavailable')),patch(module+'cached_record',return_value=dict(nucleotide_id='NZ_AB123456.1')):
                result=resolve_protein(self.args(Path(directory)),'WP_123456.1','MAKK',[self.row()])
        self.assertEqual(result['status'],'partially_downloaded')
        self.assertFalse(result['mapping_complete'])
        self.assertEqual(len(result['records']),1)
        self.assertIn('IPG unavailable',result['reason'])

    def test_public_mapping_then_internal_retrieval_and_cache_reuse(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein
        with tempfile.TemporaryDirectory() as directory:
            args=self.args(Path(directory));events=[]
            def mapping(*unused):events.append('public_mapping');return [self.public_mapping()]
            def internal(cmd,**kwargs):
                events.append('internal_retrieval');Path(cmd[cmd.index('-o')+1]).write_text('>NZ_AB123456.1\nACGTACGTACGT\n')
                return SimpleNamespace(returncode=0,stderr='')
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.map_nr_public',side_effect=mapping),patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=internal),patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',side_effect=AssertionError('Public DNA requested too early')):
                outcome=resolve_protein(args,'WP_123456.1','MAKK',[])
                cached=resolve_protein(args,'WP_123456.1','MAKK',[])
            self.assertEqual(events,['public_mapping','internal_retrieval','public_mapping'])
            self.assertEqual(outcome['status'],'downloaded')
            self.assertEqual(outcome['records'][0]['retrieval_method'],'internal_idfetch')
            self.assertEqual(outcome['records'][0]['mapping_method'],'public_official_protein_links')
            self.assertTrue(cached['records'][0]['retrieval_from_cache'])

    def test_internal_retrieval_failure_then_public_full_record_and_cache_reuse(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein
        with tempfile.TemporaryDirectory() as directory:
            args=self.args(Path(directory));events=[]
            def internal(*unused,**kwargs):events.append('internal_retrieval');return SimpleNamespace(returncode=1,stderr='unavailable')
            def public(client,accession):
                events.append('public_retrieval');return dict(nucleotide_id=accession,header=accession+' full contig',sequence='ACGTACGTACGT',source_url='https://example.test/full-record')
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.map_nr_public',return_value=[]),patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=internal),patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',side_effect=public):
                outcome=resolve_protein(args,'WP_123456.1','MAKK',[self.row()])
                cached=resolve_protein(args,'WP_123456.1','MAKK',[self.row()])
            self.assertEqual(events,['internal_retrieval','public_retrieval'])
            self.assertEqual(outcome['status'],'downloaded')
            self.assertEqual(outcome['records'][0]['mapping_method'],'internal_NucWPLinks')
            self.assertEqual(outcome['records'][0]['retrieval_method'],'public_nuccore_EFetch')
            self.assertEqual(len(outcome['records'][0]['retrieval_attempts']),2)
            self.assertTrue(cached['records'][0]['retrieval_from_cache'])

    def test_both_mapping_and_sequence_fallbacks_follow_order(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein
        with tempfile.TemporaryDirectory() as directory:
            args=self.args(Path(directory));events=[]
            def mapping(*unused):events.append('public_mapping');return [self.public_mapping()]
            def internal(*unused,**kwargs):events.append('internal_retrieval');return SimpleNamespace(returncode=1,stderr='offline')
            def public(client,accession):events.append('public_retrieval');return dict(header=accession,sequence='ACGTACGTACGT',source_url='https://example.test/record')
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.map_nr_public',side_effect=mapping),patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=internal),patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',side_effect=public):
                result=resolve_protein(args,'WP_123456.1','MAKK',[],internal_error='Internal ID unavailable')
            self.assertEqual(events,['public_mapping','internal_retrieval','public_retrieval'])
            self.assertEqual(result['status'],'partially_downloaded')
            self.assertEqual(result['mapping_attempts'][1]['status'],'error')
            self.assertFalse(result['mapping_complete'])

    def test_partial_success_retained_and_wrong_public_version_rejected(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein
        with tempfile.TemporaryDirectory() as directory:
            args=self.args(Path(directory))
            def internal(cmd,**kwargs):
                accession=cmd[cmd.index('-id')+1]
                if accession=='NZ_AB123456.1':Path(cmd[cmd.index('-o')+1]).write_text('>'+accession+'\nACGTACGTACGT\n');return SimpleNamespace(returncode=0,stderr='')
                return SimpleNamespace(returncode=1,stderr='offline')
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.map_nr_public',return_value=[]),patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=internal),patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',return_value=dict(header='NZ_AB123457.2',sequence='ACGTACGTACGT',source_url='https://example.test/wrong-version')):
                result=resolve_protein(args,'WP_123456.1','MAKK',[self.row(),self.row('NZ_AB123457.1')])
            self.assertEqual(result['status'],'partially_downloaded');self.assertEqual(len(result['records']),1)
            self.assertIn('accession/version differs',result['reason'])
            self.assertFalse((args.cache/'nucleotides/NZ_AB123457.1.fna').exists())

    def test_mapping_errors_not_absence_and_query_password_not_in_timeout_reason(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import resolve_protein,error_text
        import subprocess
        with tempfile.TemporaryDirectory() as directory:
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.map_nr_public',side_effect=ConnectionError('NCBI timed out')):
                result=resolve_protein(self.args(Path(directory)),'WP_123456.1','MAKK',[],'Internal ID timed out')
        self.assertEqual(result['status'],'mapping_request_error')
        self.assertIn('Internal ID timed out',result['reason']);self.assertIn('NCBI timed out',result['reason'])
        self.assertNotIn('example-secret',error_text(subprocess.TimeoutExpired(['sqsh','-P','example-secret'],45)))

    def test_run_preserves_partial_links_full_hit_rows_and_reports_reasons(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import run
        import csv,copy,sqlite3
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'run/nr';source.mkdir(parents=True);cache=root/'cache';(cache/'nucleotides').mkdir(parents=True)
            (source/'proteins.tsv').write_text('protein_id\tsequence\tpriority\nNR_WP_123456.1\tMAKK\t1\nNR_WP_123457.1\tMAKK\t2\n')
            (source/'hits.tsv').write_text('qseqid\tmember_id\tmember_sequence\tbitscore\nq1\tNR_WP_123456.1\tMAKK\t50\nq2\tNR_WP_123457.1\tMAKK\t40\n')
            accessions=root/'accessions.txt';accessions.write_text('WP_123456.1\nWP_123457.1\n')
            args=SimpleNamespace(root=source.parent,cache=cache,public_cache=root/'public',output=root/'out',accessions=accessions,workers=2,update_run=True)
            outcomes={}
            for index,protein in enumerate(['WP_123456.1','WP_123457.1']):
                nuc='NZ_AB12345'+str(6+index)+'.1';text='>'+nuc+'\nACGTACGTACGT\n';(cache/'nucleotides'/(nuc+'.fna')).write_text(text)
                record=dict(nucleotide_id=nuc,header=nuc,sequence='ACGTACGTACGT',source_url='https://example.test/full',evidence='official',mapping_method='internal_NucWPLinks',retrieval_method='internal_idfetch')
                outcomes[protein]=dict(protein_accession=protein,status='downloaded' if index==0 else 'partially_downloaded',reason='' if index==0 else 'Another linked contig failed both retrieval methods',records=[record],mapping_method='internal_NucWPLinks',mapping_attempts=[])
            links={protein:[] for protein in outcomes}
            events=[]
            def public(*unused):
                events.append('public')
                return dict(rows=[],status='no_links',reason='',complete=True,errors=[])
            def internal(*unused):
                self.assertEqual(events,['public','public'])
                events.append('internal')
                return links,{},[]
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.public_mapping_result',side_effect=public),patch('scripts.deepclust.providers.ncbi.nr_internal_id.internal_links',side_effect=internal),patch('scripts.deepclust.providers.ncbi.nr_internal_id.resolve_protein',side_effect=lambda args,acc,*rest:copy.deepcopy(outcomes[acc])):
                run(args)
            self.assertEqual(events,['public','public','internal'])
            with (source/'protein_to_contig.tsv').open() as f:self.assertEqual(len(list(csv.DictReader(f,delimiter='\t'))),2)
            with (source/'hits_with_nucleotides.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual([r['bitscore'] for r in rows],['50','40']);self.assertEqual(rows[1]['member_sequence'],'MAKK')
            self.assertIn('failed both retrieval methods',rows[1]['nr_failure_reason'])
            summary=json.loads((args.output/'summary.json').read_text())
            self.assertEqual(summary['proteins_with_nucleotides'],2);self.assertEqual(summary['retrieved_proteins'],1)


    def test_existing_run_record_is_adopted_without_any_network_fetch(self):
        import hashlib
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);args=self.args(root/'cache');original=root/'previous.fna'
            original.write_text('>NZ_AB123456.1 original full contig\nACGTACGTACGT\n')
            args.existing_records={'NZ_AB123456.1':dict(path=str(original),sha256=hashlib.sha256(b'ACGTACGTACGT').hexdigest(),metadata={'source_url':'https://example.test/original','evidence':'official'})}
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=AssertionError('Unnecessary internal fetch')),patch('scripts.deepclust.providers.ncbi.nr_internal_id.nucleotide_accession',side_effect=AssertionError('Unnecessary public fetch')):
                record=cached_record(args,self.row())
            self.assertEqual(record['retrieval_method'],'existing_verified_run_record')
            self.assertTrue(record['retrieval_from_cache'])
            self.assertEqual(record['sequence'],'ACGTACGTACGT')

    def test_internal_query_timeout_falls_through_without_exposing_credential(self):
        from scripts.deepclust.providers.ncbi.nr_internal_id import internal_links
        import subprocess
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);script=root/'connection.sh';script.write_text('sqsh -P test-only-secret')
            args=SimpleNamespace(connection_script=script,output=root,batch_size=50,sql_client=Path('/fixture/sqsh'),server='fixture',database='IdMain',user='readonly',query_timeout=1)
            with patch('scripts.deepclust.providers.ncbi.nr_internal_id.subprocess.run',side_effect=subprocess.TimeoutExpired(['sqsh','-P','test-only-secret'],1)):
                links,errors,rows=internal_links(args,['WP_123456.1'])
            self.assertEqual(links,{'WP_123456.1':[]});self.assertEqual(rows,[])
            self.assertIn('timed out',errors['WP_123456.1'])
            self.assertNotIn('test-only-secret',errors['WP_123456.1'])

if __name__=='__main__':unittest.main()
