import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('protein_id_entrypoint',ROOT/'retrieve_nucleotides.py')
entry=importlib.util.module_from_spec(spec);spec.loader.exec_module(entry)


class ProteinIdEntrypointTests(unittest.TestCase):
    def test_mgnify_cache_completeness_is_pinned_to_metadata_release(self):
        records=[dict(evidence=dict(metadata_release='2026_07'),sequence_kind='full')]
        self.assertTrue(entry.mgnify_release_compatible(records,'2026_07',{'full'}))
        self.assertFalse(entry.mgnify_release_compatible(records,'2027_01',{'full'}))
        self.assertFalse(entry.mgnify_release_compatible([dict(evidence={},sequence_kind='full')],'2026_07',{'full'}))
        records.append(dict(evidence=dict(metadata_release='2027_01'),sequence_kind='partial'))
        self.assertFalse(entry.mgnify_release_compatible(records,'2027_01',{'full'}))
        with tempfile.TemporaryDirectory() as tmp:
            cache=entry.Cache(Path(tmp)/'shared.sqlite')
            cache.save_outcome('mgnify','protein',dict(status='downloaded',reason=''),scope='2026_07')
            self.assertEqual(cache.outcome('mgnify','protein',scope='2026_07')['status'],'downloaded')
            self.assertIsNone(cache.outcome('mgnify','protein',scope='2027_01'))
            cache.close()

    def test_mgnify_report_does_not_combine_releases(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=entry.Cache(root/'cache.sqlite');sequence='ACGT'
            for release,kind in [('old','full'),('current','partial')]:
                cache.put('mgnify','P',dict(nucleotide_id=release,length=4,
                    sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                    sequence_kind=kind,metadata_release=release),sequence)
            states={('mgnify','P'):dict(status='downloaded',reason='')}
            summary=entry.export([('P','mgnify')],cache,states,{},root,{'full'},'current')
            self.assertEqual(summary['providers']['mgnify']['full_record'],0)
            self.assertEqual(summary['providers']['mgnify']['incomplete'],1)
            with (root/'unresolved.tsv').open() as stream:
                row=next(csv.DictReader(stream,delimiter='\t'))
            self.assertIn('configured MGnify metadata release',row['reason'])
            cache.close()

    def test_mgnify_cached_snapshot_is_reused_only_for_matching_release(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);protein='Mgnify_MGYP000000000001';ids=root/'ids.txt';ids.write_text(protein+'\n')
            sources=root/'sources.json';sources.write_text(json.dumps({'mgnify_bulk_mapping.py':{'RELEASE':'fixture_release'}}))
            config=root/'config.json';config.write_text(json.dumps(dict(contact_email='fixture@example.org',
                max_parallel_providers=1,progress_seconds=1,full_record_kinds=['full_assembly_contig'],
                sources_file=str(sources),providers={'mgnify':{}})))
            cache=entry.Cache(root/'cache/protein_nucleotide.sqlite');sequence='ACGT'
            record=dict(nucleotide_id='contig',length=4,sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                        sequence_kind='full_assembly_contig',metadata_release='fixture_release')
            cache.put('mgnify',protein,record,sequence)
            cache.save_outcome('mgnify',protein,dict(status='downloaded',reason=''),scope='fixture_release');cache.close()
            args=['--input',str(ids),'--config',str(config),'--cache',str(root/'cache'),'--output',str(root/'first')]
            with patch.object(entry,'run_provider',side_effect=AssertionError('Matching release must use cache')):
                self.assertEqual(entry.main(args),0)
            sources.write_text(json.dumps({'mgnify_bulk_mapping.py':{'RELEASE':'different_release'}}))
            args[-1]=str(root/'second')
            with patch.object(entry,'run_provider',return_value=dict(status='blocked',reason='fixture',steps=[])) as worker:
                self.assertEqual(entry.main(args),0)
            self.assertEqual(worker.call_count,1)
            report=json.loads((root/'second/report.json').read_text())
            self.assertEqual(report['providers']['mgnify']['incomplete'],1)

    def test_distinct_occurrences_on_same_contig_survive_cache_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'shared.sqlite';sequence='ACGT';digest=hashlib.sha256(sequence.encode()).hexdigest()
            cache=entry.Cache(path)
            base=dict(nucleotide_id='contig',length=4,sha256=digest,sequence_kind='full_assembly_contig')
            cache.put('mgnify','protein',dict(base,location=dict(start=1,end=2),path='/job/a'),sequence)
            cache.put('mgnify','protein',dict(base,location=dict(start=1,end=2),path='/job/b'),sequence)
            cache.put('mgnify','protein',dict(base,location=dict(start=3,end=4),path='/job/c'),sequence)
            cache.close();cache=entry.Cache(path)
            records=cache.get('mgnify','protein')
            self.assertEqual(len(records),2)
            self.assertEqual({r['evidence']['location']['start'] for r in records},{1,3})
            cache.close()

    def test_legacy_mappings_are_migrated_before_new_occurrence(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'shared.sqlite';sequence='ACGT';digest=hashlib.sha256(sequence.encode()).hexdigest()
            db=sqlite3.connect(path)
            db.executescript('CREATE TABLE sequences(digest TEXT PRIMARY KEY,length INTEGER,dna BLOB);'
                'CREATE TABLE mappings(provider TEXT,protein TEXT,nucleotide TEXT,digest TEXT,kind TEXT,evidence TEXT,checked TEXT,PRIMARY KEY(provider,protein,nucleotide,digest,kind));')
            import zlib
            db.execute('INSERT INTO sequences VALUES (?,?,?)',(digest,4,zlib.compress(sequence.encode())))
            old=dict(nucleotide_id='contig',length=4,sha256=digest,sequence_kind='full_assembly_contig',location=dict(start=1))
            db.execute('INSERT INTO mappings VALUES (?,?,?,?,?,?,?)',('mgnify','protein','contig',digest,'full_assembly_contig',json.dumps(old),'fixture'));db.commit();db.close()
            cache=entry.Cache(path);cache.put('mgnify','protein',dict(old,location=dict(start=2)),sequence)
            self.assertEqual({r['evidence']['location']['start'] for r in cache.get('mgnify','protein')},{1,2});cache.close()

    def test_followup_cache_is_reused_without_network_and_keeps_variant_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ids=root/'ids.txt';ids.write_text('metaclust_all_UPI0000000001\nmetaclust_all_UPI0000000002\n')
            cfg=root/'config.json';cfg.write_text(json.dumps(dict(contact_email='fixture@example.org',
                max_parallel_providers=1,progress_seconds=1,full_record_kinds=['full_nucleotide_record'],
                providers=dict(metaclust=dict(genbank_bridge=True)))))
            cache=entry.Cache(root/'cache/protein_nucleotide.sqlite')
            for p in ids.read_text().splitlines():
                variant=p.endswith('2');dna='ACGT'
                cache.put('metaclust',p,dict(nucleotide_id='AB123456.1',length=4,
                    sha256=hashlib.sha256(dna.encode()).hexdigest(),sequence_kind='full_nucleotide_record',
                    evidence=dict(substitutions=[dict(upi='I',source='L')] if variant else [])),dna)
                cache.save_outcome('metaclust',p,dict(status='retrieved',
                    reason='user_accepted_source_annotation_disagreement' if variant else ''))
            cache.close()
            with patch.object(entry,'run_provider',side_effect=AssertionError('Cached proteins must not be resubmitted')):
                code=entry.main(['--input',str(ids),'--config',str(cfg),'--cache',str(root/'cache'),'--output',str(root/'out')])
            self.assertEqual(code,0)
            result=json.loads((root/'out/report.json').read_text())
            self.assertEqual(result['provider_runs']['metaclust']['status'],'cached')
            self.assertEqual(result['providers']['metaclust']['incomplete'],0)
            with (root/'out/protein_to_nucleotide.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(rows[1]['reason'],'user_accepted_source_annotation_disagreement')
            self.assertEqual(json.loads(rows[1]['evidence'])['evidence']['substitutions'],[dict(upi='I',source='L')])

    def test_provider_cache_override_reuses_existing_metadata_location(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            shared=root/'existing_mgnify'
            cfg=dict(providers={'mgnify':dict(cache=str(shared),prepare_metadata=True)})
            plan=entry.make_plan('mgnify',cfg,root/'run',root/'new_cache',root/'sources.json',root/'defaults.json')
            for command in plan['commands']:
                self.assertIn(str(shared),command)
                self.assertNotIn(str(root/'new_cache/mgnify'),command)
            self.assertFalse(shared.exists())

    def test_mgnify_metadata_parquet_is_passed_to_bulk_mapping(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            metadata=root/'metadata.parquet'
            cfg=dict(providers={'mgnify':dict(prepare_metadata=True,metadata_parquet=str(metadata))})
            plan=entry.make_plan('mgnify',cfg,root/'run',root/'cache',root/'sources.json',root/'defaults.json')
            command=plan['commands'][0]
            self.assertEqual(command[command.index('--local-metadata')+1],str(metadata))

    def test_nr_requires_explicit_capability_and_uses_combined_route(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);internal=root/'internal.json'
            internal.write_text(json.dumps({key:'/fixture/'+key for key in
                ('cache','public_cache','connection_script','sql_client','fetcher','fetcher_config')}))
            config=dict(providers={'nr':dict(mapping_mode='public_then_internal',internal_config=str(internal))})
            plan=entry.make_plan('nr',config,root/'run',root/'cache',root/'sources.json',root/'defaults.json')
            self.assertTrue(plan['commands'][0][2].endswith('/providers/ncbi/nr_internal_id.py'))
            self.assertIn('--accessions-only',plan['commands'][0])
            self.assertIn('--update-run',plan['commands'][0])
            self.assertFalse((root/'run').exists())
            config['providers']['nr'].pop('internal_config')
            self.assertEqual(entry.make_plan('nr',config,root,root,root,root)['blocked_reason'],'NR_internal_configuration_required')
            config['providers']['nr']['mapping_mode']='public_only'
            self.assertTrue(entry.make_plan('nr',config,root,root,root,root)['commands'][0][2].endswith('/retrieve_nr_contigs.py'))

    def fixture(self,root):
        ids=root/'ids.txt';ids.write_text('GPD_proteome_test_1\nSRC_SRR123456_1\nGPD_proteome_test_1\nnot_a_known_id\n')
        fasta=root/'source.fna';fasta.write_text('>contig1\nACGTACGT\n>contig2\nTTTAAA\n')
        mapping=root/'mapping.tsv';mapping.write_text('protein_id\tcontig_id\nGPD_proteome_test_1\tcontig1\nGPD_proteome_test_1\tcontig2\n')
        cfg=dict(contact_email='fixture@example.org',max_parallel_providers=2,progress_seconds=1,
                 full_record_kinds=['full_mapped_contig'],providers={
                     'gpd':dict(mapping=str(mapping),fasta=str(fasta)),'src':{}})
        config=root/'config.json';config.write_text(json.dumps(cfg))
        return ids,config,mapping,fasta

    def call(self,root,ids,config,output='out',extra=()):
        return subprocess.run([sys.executable,str(ROOT/'retrieve_nucleotides.py'),
            '--input',str(ids),'--config',str(config),'--output',str(root/output),
            '--cache',str(root/'cache'),*extra],capture_output=True,text=True,timeout=60)

    def test_plan_has_no_filesystem_side_effects(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ids,cfg,_,_=self.fixture(root)
            result=self.call(root,ids,cfg,extra=['--plan'])
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertFalse((root/'out').exists());self.assertFalse((root/'cache').exists())
            plan=json.loads(result.stdout);self.assertEqual(plan['proteins'],3)
            self.assertEqual(plan['providers']['unknown']['blocked_reason'],'unrecognized_protein_namespace')

    def test_mixed_providers_duplicates_multiple_parents_and_shared_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ids,cfg,mapping,fasta=self.fixture(root)
            result=self.call(root,ids,cfg)
            self.assertEqual(result.returncode,0,result.stderr+result.stdout)
            report=json.loads((root/'out/report.json').read_text())
            self.assertEqual(report['input_rows'],4)
            self.assertEqual(report['unique_proteins'],3)
            self.assertEqual(report['unique_nucleotide_records'],2)
            with (root/'out/protein_to_nucleotide.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(rows),6)
            self.assertEqual(sum(r['status']=='recovered' for r in rows),4)
            with (root/'out/nucleotides.fna').open() as f:self.assertEqual(len(list(entry.fasta_records(f))),2)
            self.assertFalse(report['translation_performed'])
            # A second job reuses verified global records even after local source
            # assets disappear; it does not depend on the first job's FASTA files.
            mapping.unlink();fasta.unlink()
            result=self.call(root,ids,cfg,output='second')
            self.assertEqual(result.returncode,0,result.stderr+result.stdout)
            second=json.loads((root/'second/report.json').read_text())
            self.assertEqual(second['provider_runs']['gpd']['status'],'cached')
            self.assertEqual(second['unique_nucleotide_records'],2)
            self.assertEqual((root/'out/nucleotides.fna').read_bytes(),(root/'second/nucleotides.fna').read_bytes())
            # Adding a new ID submits only that ID; earlier cached IDs are not
            # handed back to the provider, even with a different source table.
            mapping.write_text('protein_id\tcontig_id\nGPD_proteome_new_1\tcontig3\n')
            new_fasta=root/'new-source.fna';new_fasta.write_text('>contig3\nCCCC\n')
            config=json.loads(cfg.read_text());config['providers']['gpd']['fasta']=str(new_fasta);cfg.write_text(json.dumps(config))
            ids.write_text(ids.read_text()+'GPD_proteome_new_1\n')
            result=self.call(root,ids,cfg,output='third')
            self.assertEqual(result.returncode,0,result.stderr+result.stdout)
            with (root/'third/work/gpd/proteins.tsv').open() as f:tasks=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual([r['protein_id'] for r in tasks],['GPD_proteome_new_1'])
            self.assertEqual(json.loads((root/'third/report.json').read_text())['unique_nucleotide_records'],3)

    def test_failed_provider_preserves_other_providers_and_accounts_for_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ids,cfg,mapping,_=self.fixture(root);mapping.unlink()
            result=self.call(root,ids,cfg)
            self.assertEqual(result.returncode,1)
            report=json.loads((root/'out/report.json').read_text())
            self.assertEqual(report['provider_runs']['gpd']['status'],'failed')
            self.assertEqual(report['provider_runs']['src']['status'],'finished')
            with (root/'out/unresolved.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(rows),4)
            self.assertEqual({r['input_row'] for r in rows},{'1','2','3','4'})

    def test_corrupt_shared_sequence_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cache=entry.Cache(Path(tmp)/'cache.sqlite');sequence='ACGT'
            cache.put('nr','NR_P1',dict(nucleotide_id='N1',length=4,
                sha256=hashlib.sha256(sequence.encode()).hexdigest(),sequence_kind='full'),sequence)
            cache.db.execute("UPDATE sequences SET length=5");cache.db.commit()
            with self.assertRaisesRegex(ValueError,'checksum failed'):cache.get('nr','NR_P1')
            cache.close()

    def test_native_namespaces_and_explicit_provider(self):
        self.assertEqual(entry.identify('WP_123456.1'),'nr')
        self.assertEqual(entry.identify('MGYP000123456'),'mgnify')
        self.assertEqual(entry.identify('Ga0075460_100103664'),'jgi')
        self.assertEqual(entry.identify('123456','jgi'),'jgi')
        self.assertEqual(entry.identify('123456'),'unknown')

    def test_img_partial_and_region_only_remain_unresolved(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);output=root/'img';output.mkdir();cache=entry.Cache(root/'cache.sqlite')
            dna='ACGT';digest=hashlib.sha256(dna.encode()).hexdigest()
            fields=['member_id','retrieval_status','retrieval_taxon','retrieval_scaffold','retrieval_length','retrieval_sha256','retrieval_fasta_id','retrieval_reason']
            with (output/'protein_to_contig.tsv').open('w') as f:
                w=csv.writer(f,delimiter='\t');w.writerow(fields)
                w.writerow(['P1','recovered','1','C1',4,digest,'1|C1',''])
                w.writerow(['P1','unresolved','2','C2','','','','missing_fasta'])
            (output/'full_contigs.fna').write_text('>1|C1\nACGT\n')
            states=entry.collect('jgi',{'P1'},dict(img_output=str(output)),root,cache)
            self.assertEqual(states['P1']['status'],'partially_downloaded')
            cache.put('jgi','P2',dict(nucleotide_id='V1',length=4,sha256=digest,sequence_kind='proviral_region'),dna)
            states={('jgi',p):s for p,s in states.items()};states[('jgi','P2')]=dict(status='recovered',reason='')
            summary=entry.export([('P1','jgi'),('P2','jgi')],cache,states,{},root,{'full_original_source_scaffold'},'fixture_release')
            self.assertEqual(summary['providers']['jgi']['incomplete'],2)
            with (root/'unresolved.tsv').open() as f:missing=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual({r['status'] for r in missing},{'partially_downloaded','full_record_unavailable'})
            cache.close()

    def test_accession_only_nr_still_uses_authoritative_mapping(self):
        import scripts.deepclust.common.nucleotide_common as common
        class Client:
            def text(self,url):
                return '<GBSet><GBSeq><GBSeq_accession-version>ABC12345.1</GBSeq_accession-version><GBSeq_sequence>maaa</GBSeq_sequence><GBQualifier><GBQualifier_name>coded_by</GBQualifier_name><GBQualifier_value>AB123456.1:1..12</GBQualifier_value></GBQualifier></GBSeq></GBSet>'
        result=common.map_nr_public(Client(),'NR_ABC12345.1',None)
        self.assertEqual(result[0]['nucleotide_accession'],'AB123456.1')
        self.assertEqual(result[0]['evidence'],'NCBI_protein_coded_by')
        with self.assertRaises(common.Unresolved):common.map_nr_public(Client(),'NR_ABC12345.1','MKKK')

    def test_imgvr_collection_checks_context_and_ambiguity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=entry.Cache(root/'cache.sqlite');dna='ACGT'
            row=dict(member_id='P1',imgvr_status='proviral_region_original_scaffold_required',imgvr_reason='host required',
                     imgvr_exported='1',imgvr_taxon_ambiguous='0',imgvr_contig_ambiguous='0',imgvr_identifier_class='exact',
                     imgvr_record_id='V1',imgvr_length='4',imgvr_sequence_sha256=hashlib.sha256(dna.encode()).hexdigest(),imgvr_sequence_kind='proviral_region')
            def table():
                with (root/'protein_to_nucleotide.tsv').open('w') as f:
                    w=csv.DictWriter(f,list(row),delimiter='\t');w.writeheader();w.writerow(row)
            table();(root/'viral_records.fna').write_text('>V1\nACGT\n')
            plan=dict(imgvr_output=str(root))
            entry.collect('jgi',{'P1'},plan,root,cache)
            self.assertEqual(cache.get('jgi','P1')[0]['sequence_kind'],'proviral_region')
            row['imgvr_taxon_ambiguous']='1';table()
            with self.assertRaisesRegex(ValueError,'Ambiguous'):entry.collect('jgi',{'P1'},plan,root,cache)
            cache.close()

    def test_accession_only_mgnify_returns_full_record_without_translation(self):
        import scripts.deepclust.common.nucleotide_common as common
        location=dict(assembly_accession='ERZ1',contig_name='C1',start=2,end=3)
        class Client:
            def json(self,url):return dict(sequence='M',study_assembly_contigs=[location])
            def text(self,url):return '>C1\nACGTACGT\n'
        with patch('scripts.deepclust.common.nucleotide_common.mgnify_bulk_locations',return_value=None),patch('scripts.deepclust.common.nucleotide_common.mgnify_pages',return_value=[dict(id='MGYA1',attributes={'pipeline-version':'5.0'})]):
            result=common.resolve_mgnify(Client(),'MGYP000001',None,Path('/unused'))
            self.assertEqual(result[0]['sequence'],'ACGTACGT')
            with self.assertRaises(common.Unresolved):common.resolve_mgnify(Client(),'MGYP000001','WRONG',Path('/unused'))


if __name__=='__main__':unittest.main()
