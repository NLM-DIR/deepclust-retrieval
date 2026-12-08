#!/usr/bin/env python3
"""Submit multi-query DeepClust representative and full searches plus refinement."""
import argparse
import json
import shlex
import subprocess
import sys
from pathlib import Path

# Import the shared submission parser from this directory when run directly.
from clustered_nr_compare import submission


def shell_command(args):
    return ' '.join(shlex.quote(str(x)) for x in args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    args = parser.parse_args()
    c = json.loads(args.config.read_text())
    rep_config = json.loads(Path(c['representative_config']).read_text())
    full_config = json.loads(Path(c['full_config']).read_text())
    for key in ('query', 'diamond', 'threads', 'search_settings', 'columns'):
        if key not in rep_config or rep_config[key] != full_config.get(key):
            raise ValueError('Search configurations differ or omit ' + key)
    if c['threads'] != full_config['threads']:
        raise ValueError('Refinement thread count differs from the searches')
    out=Path(c['output_dir']);out.mkdir(parents=True,exist_ok=True)
    receipt=out/'submission.json'
    if receipt.exists() or (out/'followup.sh').exists():
        raise FileExistsError('Submission already exists; do not submit again')
    root=Path(__file__).resolve().parents[3];runner=root/'scripts/deepclust/search/search_diamond_shards.py';here=Path(__file__).resolve().parent
    rep=submission(c['python'],runner,c['representative_config'])
    receipt.write_text(json.dumps({'status':'representative_submitted','representative':rep},indent=2)+'\n')
    full=submission(c['python'],runner,c['full_config'])
    receipt.write_text(json.dumps({'status':'searches_submitted','representative':rep,'full':full},indent=2)+'\n')
    r=Path(rep['run']);f=Path(full['run']);expanded=out/'expanded.tsv.gz';members=out/'members.faa'
    validate="import json,sys; paths=sys.argv[1:]; assert all(json.load(open(p))['status']=='complete' for p in paths), 'search merge incomplete'"
    commands=[
        [c['python'],'-c',validate,r/'summary.json',f/'summary.json'],
        [c['python'],here/'LOGAN.expand_diamond_hit_clusters.py','--hits',r/'diamond.tsv','--hits-format','diamond',
         '--hits-manifest',r/'manifest.json','--sequences',c['sequences'],'--index',c['index'],
         '--index-database',c['index_database'],'--output',expanded,'--fasta-output',members,
         '--threads',str(c['threads']),'--memory-limit',c['memory_limit']],
        [c['python'],here/'refine_deepclust_batch.py','--query',rep_config['query'],'--expansion',expanded,
         '--members',members,'--representative-manifest',r/'manifest.json','--full-manifest',f/'manifest.json',
         '--diamond',r/'diamond-blast','--output',out/'refined','--threads',str(c['threads']),
         '--direct-hits',f/'diamond.with_headers.tsv']]
    script=out/'followup.sh';script.write_text('#!/bin/bash\nset -eu\n'+'\n'.join(shell_command(x) for x in commands)+'\n')
    scheduler=full_config['scheduler']
    command=[scheduler['qsub'],'-clear','-terse','-P',scheduler['project'],'-q',scheduler['queue'],
             '-S',scheduler['shell'],'-wd',str(out),'-o',str(out),'-e',str(out),'-N','deepclust_batch',
             '-hold_jid',rep['merge_job_id']+','+full['merge_job_id'],
             '-pe',scheduler['parallel_environment'],str(c['threads']),'-l',scheduler['worker_resources'],str(script)]
    job=subprocess.check_output(command,text=True).strip()
    state={'status':'submitted','representative':rep,'full':full,'followup_job_id':job}
    receipt.write_text(json.dumps(state,indent=2)+'\n');print(json.dumps(state,indent=2))


if __name__ == '__main__': main()
