"""End-to-end NR fixtures verify classification, shared hashes and representative choice."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest

import duckdb
ROOT=Path(__file__).resolve().parents[1]


class NRCategoryTest(unittest.TestCase):
    def test_all_deflines_and_one_hash_per_sequence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);helper=root/'native'
            subprocess.run([shutil.which('g++'),'-O2','-std=c++17','-static-libstdc++','-static-libgcc',str(ROOT/'src/deepclust/nr_category_scan.cpp'),'-lcrypto','-lz','-o',str(helper)],check=True)
            index=root/'index';line=hashlib.sha256(b'AAA').hexdigest().encode()+b'\n'
            subprocess.run([str(helper),'build',str(index),'8'],input=line,check=True)
            taxonomy=root/'taxonomy';taxonomy.write_bytes(bytes([0,1,5,4,3]));mask=root/'mask';mask.write_bytes(b'\0')
            definitions=root/'deflines';definitions.write_text('0\tZZZ\t3\t3\n0\tAAA\t3\t3\n0\tBBB\t4\t4\n1\tCCC\t1\t1\n1\tDDD\t2\t2\n')
            output=root/'scan'
            with definitions.open('rb') as stream:
                result=subprocess.run([str(helper),'scan',str(index),'8',str(taxonomy),str(mask),str(stream.fileno()),str(output),'1'],input=b'0\tccc\n1\taaa\xff\n',pass_fds=(stream.fileno(),),capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr.decode())
            self.assertEqual(mask.read_bytes(),bytes([(1<<1)|(1<<5)]))
            with gzip.open(output/'outside.tsv.gz.partial','rt') as stream:rows=[line.strip().split('\t') for line in stream]
            self.assertEqual([(r[1],r[2]) for r in rows],[('3','BBB'),('4','AAA')])
            self.assertTrue(all(r[0]==hashlib.sha256(b'CCC').hexdigest() for r in rows))
            self.assertEqual(json.loads((output/'scan.json').read_text())['defline_rows'],5)
            self.assertEqual(json.loads((output/'scan.json').read_text())['blast_stop_bytes_decoded'],1)

    def test_two_volume_scan_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=root/'taxonomy';cache.mkdir();source=root/'taxonomy_source';source.mkdir();output=root/'output'
            parents={1:1,2:1,2157:1,2759:1,33208:2759,33090:2759,4751:2759,10239:1,99999:2759,99998:2759}
            names={1:'root',2:'Bacteria',2157:'Archaea',2759:'Eukaryota',33208:'Metazoa',33090:'Viridiplantae',4751:'Fungi',10239:'Viruses',99999:'fixture protist',99998:'unclassified eukaryotes'}
            members={'nodes.dmp':''.join(f'{i}\t|\t{p}\t|\tno rank\t|\n' for i,p in parents.items()),
                     'names.dmp':''.join(f'{i}\t|\t{name}\t|\t\t|\tscientific name\t|\n' for i,name in names.items()),
                     'merged.dmp':'99997\t|\t99999\t|\n','delnodes.dmp':''}
            archive=source/'taxdump.tar.gz'
            with tarfile.open(archive,'w:gz') as tar:
                for name,text in members.items():
                    body=text.encode();info=tarfile.TarInfo(name);info.size=len(body);tar.addfile(info,io.BytesIO(body))
            (source/'download.json').write_text(json.dumps(dict(md5=hashlib.md5(archive.read_bytes()).hexdigest(),url='fixture')))
            entries=[ [('AAA00003.1','AAA',2),('AAA00009.1','CCC',33208),('AAA00007.1','DDD',99999),('AAA00002.1','DDD',33090)],
                      [('AAA00001.1','AAA',2157),('AAA00005.1','DDD',99997),('AAA00006.1','DDD',4751),('AAA00010.1','EEE',10239),('AAA00004.1','FFF',99998),('AAA00012.1','AAA*',2157),('AAA00013.1','GGG*HHH*',10239)] ]
            for i,records in enumerate(entries):
                fasta=root/f'volume{i}.faa';taxmap=root/f'volume{i}.taxids';prefix=root/f'vol.{i:03}'
                fasta.write_text(''.join(f'>{acc}\n{seq}\n' for acc,seq,tax in records));taxmap.write_text(''.join(f'{acc}\t{tax}\n' for acc,seq,tax in records))
                result=subprocess.run([shutil.which('makeblastdb'),'-in',str(fasta),'-dbtype','prot','-parse_seqids','-taxid_map',str(taxmap),'-out',str(prefix)],capture_output=True)
                self.assertEqual(result.returncode,0,result.stderr.decode())
            alias=subprocess.run([shutil.which('blastdb_aliastool'),'-dblist',str(root/'vol.000')+' '+str(root/'vol.001'),'-dbtype','prot','-out',str(root/'nr'),'-title','fixture NR'],capture_output=True)
            self.assertEqual(alias.returncode,0,alias.stderr.decode())
            data=b''.join(x.encode()+b'\n' for x in sorted(hashlib.sha256(x.encode()).hexdigest() for x in ['AAA','CCC','ZZZ']))
            hashes=root/'input.gz';hashes.write_bytes(gzip.compress(data,mtime=0));s=hashes.stat()
            input_receipt=root/'input.json';input_receipt.write_text(json.dumps(dict(status='complete',input=dict(query=dict(input=dict(alphabet=20))),output=dict(path=str(hashes),bytes=s.st_size,mtime_ns=s.st_mtime_ns),output_lines=3,output_text_sha256=hashlib.sha256(data).hexdigest())))
            labels=['Unclassified','Animals','Plants','Fungi','Protists','Bacteria','Archaea','Viruses']
            anchors={str(t):dict(category=c,name=names[t]) for t,c in [(33208,1),(33090,2),(4751,3),(2759,4),(2,5),(2157,6),(10239,7)]}
            config=dict(output_dir=str(output),db_prefix=str(root/'nr'),blastdbcmd=shutil.which('blastdbcmd'),input_receipt=str(input_receipt),cxx=shutil.which('g++'),decoder_command=[shutil.which('gzip'),'-dc','{input}'],prefix_bits=8,workers=2,progress_every=1,heartbeat_seconds=0.1,metadata_timeout=30,request_timeout=30,download_attempts=1,retry_seconds=0,duckdb_memory_limit='256MB',duckdb_threads=2,duckdb_temp_directory=str(root/'ducktmp'),output_format='parquet',categories=labels,taxonomy=dict(cache_dir=str(cache),source_dir=str(source),url='fixture',md5_url='fixture',max_taxid=1000000,max_lineage_depth=100,eukaryota_taxid=2759,major_eukaryote_taxids=[33208,33090,4751],unresolved_name_tokens=['unclassified','uncultured','unidentified','environmental'],anchors=anchors))
            cfg=root/'job.json';cfg.write_text(json.dumps(config));command=[sys.executable,str(ROOT/'scripts/deepclust/hashing/nr_category_compare.py'),'--config',str(cfg)]
            run=subprocess.run(command,capture_output=True,timeout=90)
            self.assertEqual(run.returncode,0,run.stderr.decode()+'\n'+run.stdout.decode())
            result=json.loads((output/'summary.json').read_text())
            self.assertEqual(result['input_hashes_found_in_NR'],2);self.assertEqual(result['input_hashes_absent_from_NR'],1)
            self.assertEqual(result['matched_input_category_counts']['Animals'],1)
            self.assertEqual(result['matched_input_category_counts']['Bacteria'],1)
            self.assertEqual(result['matched_input_category_counts']['Archaea'],1)
            self.assertEqual(result['matched_input_hashes_in_multiple_categories'],1)
            rows=duckdb.sql('SELECT category,protein_accession FROM read_parquet(?)',params=[str(output/'NR_outside_input.representatives.parquet')]).fetchall()
            self.assertEqual(sorted(rows),sorted([('Protists','AAA00005.1'),('Plants','AAA00002.1'),('Fungi','AAA00006.1'),('Viruses','AAA00010.1'),('Viruses','AAA00013.1'),('Unclassified','AAA00004.1')]))
            self.assertEqual(result['NR_outside_input_representative_rows'],6)
            internal=duckdb.sql("SELECT sha256 FROM read_parquet(?) WHERE protein_accession='AAA00013.1'",params=[str(output/'NR_outside_input.representatives.parquet')]).fetchone()[0]
            self.assertEqual(internal,hashlib.sha256(b'GGG*HHH').hexdigest())
            before=(output/'volumes/vol.000/complete.json').stat().st_mtime_ns
            run=subprocess.run(command,capture_output=True,timeout=60)
            self.assertEqual(run.returncode,0,run.stderr.decode())
            self.assertEqual((output/'volumes/vol.000/complete.json').stat().st_mtime_ns,before)
            config['output_format']='tsv.gz';cfg.write_text(json.dumps(config))
            run=subprocess.run(command,capture_output=True,timeout=60);self.assertEqual(run.returncode,0,run.stderr.decode())
            with gzip.open(output/'NR_outside_input.representatives.tsv.gz','rt') as stream:
                lines=stream.read().splitlines()
            self.assertEqual(len(lines),7);self.assertEqual(lines[0],'sha256\tcategory\tprotein_accession\ttaxid')
            self.assertFalse((output/'NR_outside_input.representatives.parquet').exists())


if __name__=='__main__':unittest.main()
