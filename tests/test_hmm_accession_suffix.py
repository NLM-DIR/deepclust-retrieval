import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'/'deepclust'))
from prepare_hmm_accession_suffix import prepare


class AccessionSuffixTest(unittest.TestCase):
    @unittest.skipUnless(shutil.which('makeblastdb'),'BLAST tools unavailable')
    def test_suffix_includes_accession_and_preserves_original_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source';source.mkdir();db=root/'proteins';run=root/'new'
            subprocess.run(['makeblastdb','-in','-','-title','suffix fixture','-dbtype','prot','-blastdb_version','4','-out',str(db)],
                           input=b'>a\nMAAA\n>b\nMCCC\n>c\nMDDD\n',stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
            model=source/'model.hmm';model.write_text('test model')
            binary=root/'binary';binary.write_text('test binary')
            fingerprints=[]
            for ext in ['.pin','.phr','.psq']:
                p=Path(str(db)+ext);st=p.stat();fingerprints.append(dict(path=str(p),bytes=st.st_size,mtime_ns=st.st_mtime_ns))
            manifest=dict(config=dict(engine='hmmscan',length_limit=100000),
                          executables=dict(hmmscan=dict(sha256=hashlib.sha256(binary.read_bytes()).hexdigest())),
                          volumes=[dict(prefix=str(db),sequences=3,letters=12,fingerprints=fingerprints)])
            (source/'manifest.json').write_text(json.dumps(manifest))
            cfg=dict(source_run=str(source),source_task=1,database=str(db),output=str(run),start_accession='b',
                     engine='hmmscan',length_limit=100000,model=str(model),hmmscan=str(binary),blastdbcmd=shutil.which('blastdbcmd'))
            config=root/'config.json';config.write_text(json.dumps(cfg));captured=[]
            def freeze(config,cfg,run,model,items,total,keys,extra,*rest):
                captured.append((items,total))
                for src,name in extra:shutil.copyfile(src,run/name)
            with patch('prepare_hmm_accession_suffix.validate_config',return_value='model'),patch('prepare_hmm_accession_suffix.freeze_run',side_effect=freeze):
                prepare(config)
            item=captured[0][0][0]
            self.assertEqual((item['start_oid_zero_based'],item['sequences'],item['letters'],item['source_sequences']),(1,2,8,3))
            output=subprocess.check_output([cfg['blastdbcmd'],'-db',str(run/'suffix'),'-entry','all','-outfmt','%t'],text=True)
            self.assertEqual(output.splitlines(),['b','c'])


if __name__=='__main__':unittest.main()
