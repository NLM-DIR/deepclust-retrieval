#!/usr/bin/env python3
"""Opt-in real-HMMER test of accession resume, torn rows and length exclusions."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.deepclust.hmm.resume_hmmscan import checkpoint, resume
from scripts.deepclust.search.search_hmm_shards import sha, merge


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--config',required=True)
    args=parser.parse_args();cfg=json.loads(Path(args.config).read_text())
    with tempfile.TemporaryDirectory(prefix='hmm-checkpoint-test-',dir=os.environ[cfg['scratch_env']]) as tmp:
        root=Path(tmp);db=root/'proteins';run=root/'run'
        consensus=subprocess.check_output([cfg['hmmemit'],'-c',cfg['model']]).decode()
        sequences=[''.join(record.splitlines()[1:]) for record in consensus.split('>')[1:]]
        # Exclusions on both sides of the eventual checkpoint; X remains allowed.
        sequences.insert(2,'A'*100001);sequences.append('AXAXAXAXAXAX');sequences.append('A'*100001)
        fasta=''.join(f'>fixture_{i:04d}\n{sequence}\n' for i,sequence in enumerate(sequences))
        subprocess.run([cfg['makeblastdb'],'-in','-','-title','Accession checkpoint fixture',
                        '-dbtype','prot','-blastdb_version',str(cfg.get('blastdb_version',4)),'-out',str(db)],
                       input=fasta.encode(),stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
        conf=json.loads(Path(cfg['template_config']).read_text())
        conf.update(database=str(db),model=cfg['model'],output=str(run),hmm_threads=5,
                    model_storage=dict(mode='shared'))
        conf['scheduler']['slots']=8
        config=root/'config.json';config.write_text(json.dumps(conf))
        for mode in ['prepare','worker']:
            command=[cfg['python'],cfg['runner'],mode]
            command+=['--config',str(config)] if mode=='prepare' else ['--run',str(run),'--task','1']
            subprocess.run(command,check=True,stdout=subprocess.PIPE)
        baseline=json.loads((run/'shard_001.complete.json').read_text())
        full={name:(run/f'shard_001.{name}.hmmscan.tbl').read_bytes() for name in ['hits','domains']}
        expected_excluded=gzip.open(run/'shard_001.excluded.tsv.gz','rt').read()
        # Simulate independently flushed output buffers, both cut mid-row.
        def interrupted(data,column,cutoff):
            output=[]
            for line in data.splitlines(keepends=True):
                if not line.startswith(b'#') and line.strip():
                    index=int(line.split()[column].split(b'_')[1])
                    if index>=cutoff:
                        return b''.join(output)+line[:max(1,len(line)//2)]
                output.append(line)
            raise AssertionError('Fixture lacks cutoff query')
        (run/'shard_001.hits.partial').write_bytes(interrupted(full['hits'],2,39))
        (run/'shard_001.domains.partial').write_bytes(interrupted(full['domains'],3,36))
        originals={name:sha(run/f'shard_001.{name}.partial') for name in full}
        for name in ['complete.json','hits.tbl','domains.tbl','hits.hmmscan.tbl','domains.hmmscan.tbl','qc.json']:
            (run/('shard_001.'+name)).unlink()
        state=baseline.copy();state.update(status='failed',job_id=cfg['fixture_source_job_id'])
        (run/'shard_001.status.json').write_text(json.dumps(state))
        cp=checkpoint(run,1)
        assert 2<cp['start_oid_zero_based']<39
        assert len(cp['prefix_excluded'])==1
        resumed=resume(dict(run=str(run),checkpoint_root=str(root/'checkpoints'),qstat=cfg['qstat'],
                            source_job_id=cfg['fixture_source_job_id']),1)
        for name in ['hits','domains']:
            assert resumed['outputs'][name]['sha256']==baseline['outputs'][name]['sha256'],name
            assert sha(run/f'shard_001.{name}.partial')==originals[name], 'original changed'
        assert resumed['qc']==baseline['qc']
        assert gzip.open(run/'shard_001.excluded.tsv.gz','rt').read()==expected_excluded
        merge(run);summary=json.loads((run/'summary.json').read_text())
        try:
            resume(dict(run=str(run)),1)
        except ValueError as e:assert 'completed shard' in str(e)
        else:raise AssertionError('Completed shard was not protected')
        receipt=dict(status='complete',database_version=cfg.get('blastdb_version',4),checkpoint=cp,
                     qc=resumed['qc'],normalized_outputs=resumed['outputs'],merged_summary=summary,
                     validations=['Exact normalized hit and domain checksums match uninterrupted hmmscan',
                                  'Original torn tables remain byte-for-byte unchanged',
                                  'Different buffer flush positions and incomplete final rows recovered',
                                  'Overlength exclusions before and after checkpoint retain original OIDs',
                                  'Existing full-run merger accepts validated continuation',
                                  'Completed shard cannot be resumed'],
                     protein_fasta_written=False)
        Path(cfg['receipt']).write_text(json.dumps(receipt,indent=2)+'\n')
        print(json.dumps({k:receipt[k] for k in ['status','database_version','qc','validations']}),flush=True)


if __name__=='__main__':main()
