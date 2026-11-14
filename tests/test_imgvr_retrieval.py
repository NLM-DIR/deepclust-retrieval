import argparse
import contextlib
import csv
import gzip
import json
import io
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
from scripts.deepclust.providers.imgvr.imgvr_nucleotide_index import run as build_index
from scripts.deepclust.providers.imgvr.imgvr_cached_contigs import run as retrieve, original_scaffold_coverage
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
import pyarrow as pa
import pyarrow.parquet as pq


class IndexTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory=tempfile.TemporaryDirectory();cls.binary=Path(cls.directory.name)/'fai_tee'
        compiler=shutil.which('g++')
        if not compiler:raise unittest.SkipTest('C++ compiler unavailable')
        subprocess.run([compiler,'-O2','-std=c++17',str(ROOT/'src/deepclust/fasta_fai_tee.cpp'),'-o',str(cls.binary)],check=True)

    @classmethod
    def tearDownClass(cls):cls.directory.cleanup()

    def test_native_fai_offsets_and_invalid_wrapping(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'out.fai';text=b'>one comment\r\nACGT\r\nAC\r\n>two\nGGT\nCCA'
            result=subprocess.run([str(self.binary),str(p),'1'],input=text,capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr);self.assertEqual(result.stdout,text)
            self.assertEqual(p.read_text(),'one\t6\t14\t4\t6\ntwo\t6\t29\t3\t4\n')
            for bad in [b'>bad\nAA\nA\nAA\n',b'>bad\n',b'AAA\n',b'>bad\nAA A\n']:
                self.assertNotEqual(subprocess.run([str(self.binary),str(p),'1'],input=bad,capture_output=True).returncode,0)

    def test_full_original_scaffold_coverage_requires_same_source(self):
        def row(kind,taxon,scaffold):return dict(imgvr_exported=1,imgvr_sequence_kind=kind,imgvr_taxon=taxon,imgvr_original_scaffold=scaffold)
        links={'already_full':[row('proviral_region','1','a'),row('full_viral_contig','1','a')],
               'wrong_parent':[row('proviral_region','1','a'),row('full_viral_contig','1','b')],
               'wrong_taxon':[row('proviral_region','1','a'),row('full_viral_contig','2','a')],
               'host_cached':[row('proviral_region','3','b')]}
        summary,pending=original_scaffold_coverage(links,{('host_cached','3','b')})
        self.assertEqual(summary['proviral_proteins_with_full_scaffold_in_VR'],1)
        self.assertEqual(summary['original_host_scaffold_pending'],2)
        self.assertEqual({p for p,_,_ in pending},{'wrong_parent','wrong_taxon'})

    def test_bgzf_catalogue_and_random_access_reuse(self):
        paths={name:shutil.which(name) for name in ['bgzip','pigz','samtools']}
        if not all(paths.values()):self.skipTest('BGZF/pigz/samtools unavailable')
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);dna=p/'source.gz';metadata=p/'metadata.tsv';out=p/'index'
            name='IMGVR_UViG_1_000001|1|Ga1_contig|whole';name2='IMGVR_UViG_2_000001|2|Ga2_contig|4-9';long_name='IMGVR_UViG_3_000001|3|Ga3_contig|whole'
            long_sequence='ACGT'*40000
            long_record='>'+long_name+'\n'+''.join(long_sequence[i:i+80]+'\n' for i in range(0,len(long_sequence),80))
            long_record+='>IMGVR_UViG_3_000001|3|Ga3_other_contig|whole\nGGCC\n'
            dna.write_bytes(gzip.compress((long_record+'>'+name+'\nACGT\nAC\n>'+name2+'\nGGTA\nCC\n').encode()))
            with metadata.open('w') as f:
                w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['UVIG','Taxon_oid','Scaffold_oid',"Coordinates ('whole' if the UViG is the entire contig)",'Topology','Length']);w.writerows([['IMGVR_UViG_1_000001','1','Ga1_contig','whole','Linear','6'],['IMGVR_UViG_2_000001','2','Ga2_contig','4-9','Provirus','6'],['IMGVR_UViG_3_000001','3','Ga3_contig','whole','GVMAG',str(len(long_sequence)+4)]])
            manifest=p/'manifest.json';manifest.write_text(json.dumps(dict(release='fixture',files=[dict(role='nucleotide_gzip',file_id='fixture_nucleotide',file_name='dna.gz',path=str(dna),bytes=dna.stat().st_size),dict(role='metadata',file_name='IMGVR_all_Sequence_information.tsv',path=str(metadata),bytes=metadata.stat().st_size)])))
            args=argparse.Namespace(manifest=manifest,output=out,release='fixture',pigz=Path(paths['pigz']),bgzip=Path(paths['bgzip']),fai_tee=self.binary,threads=2,compression_level=1,heartbeat_seconds=.02,memory_limit='1GB')
            with contextlib.redirect_stdout(io.StringIO()):receipt=build_index(args)
            self.assertEqual(receipt['nucleotide_records'],4);self.assertEqual(receipt['records_without_metadata'],0)
            self.assertGreater((out/'nucleotides.fa.bgz.gzi').stat().st_size,8)
            result=subprocess.run([paths['samtools'],'faidx',str(out/'nucleotides.fa.bgz'),name2],capture_output=True,text=True,check=True)
            self.assertEqual(''.join(result.stdout.splitlines()[1:]),'GGTACC')
            result=subprocess.run([paths['samtools'],'faidx',str(out/'nucleotides.fa.bgz'),long_name],capture_output=True,text=True,check=True)
            self.assertEqual(''.join(result.stdout.splitlines()[1:]),long_sequence)
            with patch('scripts.deepclust.providers.imgvr.imgvr_nucleotide_index.subprocess.Popen',side_effect=AssertionError('must reuse cache')),contextlib.redirect_stdout(io.StringIO()):self.assertEqual(build_index(args),receipt)
            proteins=p/'proteins';(proteins/'protein_headers').mkdir(parents=True)
            (proteins/'protein_index_ready.json').write_text(json.dumps({'input':{'release':'fixture'}}))
            membership=[dict(gene=gene,uvig=uvig,taxon=taxon,kind=kind) for gene,uvig,taxon,kind in [
                ('Ga1_gene','IMGVR_UViG_1_000001','1','Ga'),('Ga2_gene','IMGVR_UViG_2_000001','2','Ga'),
                ('old_gene','IMGVR_UViG_1_000001','1','legacy'),('Ga3_gene','IMGVR_UViG_1_000001','1','Ga'),
                ('Ga3_gene','IMGVR_UViG_2_000001','2','Ga'),('Ga4_gene','IMGVR_UViG_4_000001','4','Ga'),
                ('Ga5_gene','IMGVR_UViG_1_000001','99','Ga'),('Ga6_gene','IMGVR_UViG_3_000001','3','Ga')]]
            pq.write_table(pa.Table.from_pylist(membership),proteins/'protein_headers/part-0.parquet')
            blast=p/'hits.tsv'
            original=[dict(qseqid=str(i),member_id=accession,member_sequence='MAA',bitscore='45.7') for i,accession in enumerate([
                'Env_JGI_Aquatic_Ga1_gene','Env_JGI_Aquatic_Ga1_gene','Env_JGI_Ga2_gene','Env_JGI_old_gene',
                'Env_JGI_Ga3_gene','Env_JGI_Ga99_missing','NR_123','Env_JGI_Ga4_gene','Env_JGI_Ga5_gene','Env_JGI_Ga6_gene'])]
            with blast.open('w') as f:w=csv.DictWriter(f,fieldnames=list(original[0]),delimiter='\t');w.writeheader();w.writerows(original)
            request=argparse.Namespace(blast=blast,accessions=None,protein_index=proteins,nucleotide_index=out,output=p/'retrieved',samtools=Path(paths['samtools']),protein_column='member_id',release='fixture',memory_limit='1GB',id_format='deepclust',fields=None,threads=2,include_candidates=False,resume=False,wait_for_index=False,line_width=80,poll_seconds=.02,max_wait_hours=1)
            with contextlib.redirect_stdout(io.StringIO()):summary=retrieve(request)
            self.assertEqual(summary['requested_IMG_proteins'],8);self.assertEqual(summary['matched_proteins'],7)
            self.assertEqual(summary['exact_native_id_proteins'],6);self.assertEqual(summary['nucleotide_records'],2)
            self.assertEqual(summary['unambiguous_exact_proteins_exported'],2)
            self.assertEqual(summary['proteins_with_taxon_ambiguity'],1);self.assertEqual(summary['legacy_candidate_proteins'],1)
            self.assertEqual(summary['proviral_region_proteins'],1)
            self.assertEqual(summary['proteins_with_contig_ambiguity'],1)
            with (request.output/'protein_to_nucleotide.tsv').open() as f:mapped=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(mapped),12)
            for row in mapped:
                source=original[int(row['qseqid'])]
                for key,value in source.items():self.assertEqual(row[key],value)
            self.assertEqual([r['imgvr_status'] for r in mapped if r['member_id']=='Env_JGI_Ga2_gene'],['proviral_region_original_scaffold_required'])
            self.assertEqual([r['imgvr_status'] for r in mapped if r['member_id']=='NR_123'],['not_IMG_accession'])
            self.assertEqual([r['imgvr_status'] for r in mapped if r['member_id']=='Env_JGI_Ga4_gene'],['nucleotide_not_in_completed_index'])
            self.assertEqual([r['imgvr_status'] for r in mapped if r['member_id']=='Env_JGI_Ga5_gene'],['protein_nucleotide_taxon_mismatch'])
            self.assertEqual({r['imgvr_status'] for r in mapped if r['member_id']=='Env_JGI_Ga6_gene'},{'multiple_contig_candidates'})
            self.assertFalse(any(r['imgvr_exported']=='1' for r in mapped if r['member_id']=='Env_JGI_old_gene'))
            request.resume=True
            with contextlib.redirect_stdout(io.StringIO()):self.assertEqual(retrieve(request)['nucleotide_records'],2)
            request.output=p/'with_candidates';request.include_candidates=True;request.resume=False
            with contextlib.redirect_stdout(io.StringIO()):self.assertEqual(retrieve(request)['proteins_with_exported_sequences'],5)
            img_cache=p/'img_cache';cache=ProjectCache(img_cache);project=cache.project('Ga2','2')
            host=p/'host.fna';host.write_text('>Ga2_contig\nCCCGGTACCAAA\n')
            gff=p/'host.gff';gff.write_text('Ga2_contig\tfixture\tCDS\t4\t9\t.\t+\t0\tID=Ga2_gene;protein_id=Ga2_gene\n')
            gv,_,_=cache.fetch(project,'gff',gff.as_uri(),'host.gff','gff',gff.stat().st_size)
            nv,_,_=cache.fetch(project,'nucleotide',host.as_uri(),'host.fna','nucleotide',host.stat().st_size)
            cache.index_project(project,gv,nv);cache.db.close()
            host_request=argparse.Namespace(**vars(request));host_request.img_cache=img_cache;host_request.output=p/'with_host_cache'
            with contextlib.redirect_stdout(io.StringIO()):host_summary=retrieve(host_request)
            self.assertEqual(host_summary['host_scaffolds']['found_proteins'],1)
            self.assertEqual(host_summary['original_host_scaffold_pending'],1)
            self.assertIn('CCCGGTACCAAA',(host_request.output/'host_scaffolds/full_contigs.fna').read_text())
            raw=p/'headerless.tsv'
            with raw.open('w') as f:
                w=csv.DictWriter(f,fieldnames=list(original[0]),delimiter='\t',lineterminator='\n');w.writerows(original[:2])
            request.blast=raw;request.output=p/'headerless';request.fields=','.join(original[0])
            with contextlib.redirect_stdout(io.StringIO()):self.assertEqual(retrieve(request)['input_rows'],2)
            accessions=p/'native_ids.txt';accessions.write_text('Ga1_gene\nGa2_gene\n')
            request.blast=None;request.accessions=accessions;request.output=p/'native';request.fields=None;request.id_format='native';request.protein_column='protein_id'
            with contextlib.redirect_stdout(io.StringIO()):self.assertEqual(retrieve(request)['matched_proteins'],2)
            request.resume=True;accessions.write_text('Ga1_gene\n')
            with self.assertRaisesRegex(FileExistsError,'identical'):retrieve(request)
            request.release='wrong'
            with self.assertRaisesRegex(ValueError,'releases differ'):retrieve(request)
            bad=p/'bad.gz';bad.write_bytes(gzip.compress(b'>empty\n'))
            data=json.loads(manifest.read_text());data['files'][0].update(path=str(bad),bytes=bad.stat().st_size)
            bad_manifest=p/'bad_manifest.json';bad_manifest.write_text(json.dumps(data))
            args.manifest=bad_manifest;args.output=p/'failed_index'
            with contextlib.redirect_stdout(io.StringIO()),self.assertRaisesRegex(RuntimeError,'pipeline failed'):build_index(args)
            self.assertFalse((args.output/'ready.json').exists())


if __name__=='__main__':unittest.main()
