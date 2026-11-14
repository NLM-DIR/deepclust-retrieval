#!/usr/bin/env python3
"""Opt-in farm integration fixture: streamed BLAST input and staged serial hmmscan."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',required=True)
    args=parser.parse_args();cfg=json.loads(Path(args.config).read_text())
    with tempfile.TemporaryDirectory(prefix='hmm-smoke-',dir=os.environ[cfg['scratch_env']]) as tmp:
        root=Path(tmp);db=root/'proteins'
        fasta=subprocess.check_output([cfg['hmmemit'],'-c',cfg['model']])
        fasta+=b'>fixture_X_allowed\nAXAXAXAXAXAX\n>fixture_overlength\n'+b'A'*100001+b'\n'
        subprocess.run([cfg['makeblastdb'],'-in','-','-title','HMM serial pipeline fixture',
                        '-dbtype','prot','-blastdb_version','4','-out',str(db)],
                       input=fasta,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
        run=root/'run';c=json.loads(Path(cfg['template_config']).read_text())
        c.update(database=str(db),model=cfg['model'],output=str(run),hmm_threads=0,
                 model_storage=dict(mode='node_local',scratch_env=cfg['scratch_env']))
        c['scheduler']['slots']=3
        conf=root/'config.json';conf.write_text(json.dumps(c))
        for mode in ['prepare','worker','merge']:
            cmd=[cfg['python'],cfg['runner'],mode]
            cmd+=['--config',str(conf)] if mode=='prepare' else ['--run',str(run)]
            if mode=='worker':cmd+=['--task','1']
            subprocess.run(cmd,check=True)
        result=json.loads((run/'summary.json').read_text())
        expected=json.loads(Path(cfg['baseline_receipt']).read_text())['summary']
        assert result['qc']==dict(input_records=70,retained_records=69,excluded_records=1)
        for key in ['hits','domains']:
            assert result['outputs'][key]['sha256']==expected['outputs'][key]['sha256'],key
        worker=json.loads((run/'shard_001.complete.json').read_text())
        assert worker['model_storage']['mode']=='node_local'
        assert not Path(worker['model_storage']['directory']).exists()
        result.update(validation='Normalized hits/domain files exactly match the earlier threaded fixture; X retained, overlength excluded, staged models removed.',
                      source_fasta_written=False)
        Path(cfg['receipt']).write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(result),flush=True)


if __name__=='__main__':main()
