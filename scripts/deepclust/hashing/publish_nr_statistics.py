#!/usr/bin/env python3
"""Publish completed NR results into the repository's one consolidated stats file."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import copy
import fcntl
import json
from pathlib import Path
import subprocess
import time

from scripts.deepclust.hashing.hash_all_deepclust import atomic_json,fingerprint


def write_consolidated(path,section,result):
    lock=path.with_name('.project-evidence.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    data=json.loads(path.read_text());data.setdefault('records',{})[section]=result
    compact=copy.deepcopy(data);substitutions={}
    for name,table in compact.get('tables',{}).items():
        if not isinstance(table,dict) or not isinstance(table.get('rows'),list):continue
        token='__COMPACT_ROWS_'+name+'__';rows=table['rows'];table['rows']=token
        substitutions[json.dumps(token)]='[\n'+',\n'.join('        '+json.dumps(row,ensure_ascii=False,separators=(',',':')) for row in rows)+'\n      ]'
    text=json.dumps(compact,indent=2,ensure_ascii=False)
    for token,rows in substitutions.items():
        if text.count(token)!=1:raise ValueError('Ambiguous statistics serialization marker')
        text=text.replace(token,rows)
    if json.loads(text)!=data:raise ValueError('Statistics serialization mismatch')
    temporary=path.with_name(path.name+'.partial');temporary.write_text(text+'\n');temporary.replace(path)
    lock.close()


def publish(config,result):
    settings=config['statistics'];repo=Path(settings['repo']);stats=Path(settings['file']).resolve()
    relative=str(stats.relative_to(repo.resolve()));git=[settings['git'],'-C',str(repo)]
    branch=subprocess.check_output(git+['branch','--show-current'],text=True).strip()
    if branch!=settings['branch']:raise ValueError('Publication branch changed')
    if subprocess.run(git+['diff','--cached','--quiet']).returncode:raise RuntimeError('Staged changes exist; statistics publication left pending')
    write_consolidated(stats,settings['section'],result)
    if subprocess.run(git+['diff','--quiet','--',relative]).returncode:
        subprocess.run(git+['-c','user.email='+settings['email'],'commit','--only','-m','Update consolidated NR classification statistics','--',relative],check=True)
    subprocess.run(git+['push','origin',settings['branch']],check=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True);args=parser.parse_args();config=json.loads(args.config.read_text());output=Path(config['output_dir'])
    status=output/'statistics_publication.status.json'
    while not (output/'summary.json').exists():
        if (output/'status.json').exists():
            state=json.loads((output/'status.json').read_text())
            if state['stage'].startswith('failed') or state['stage']=='interrupted':
                atomic_json(status,dict(status='waiting_for_scan_recovery',scan_stage=state['stage'],updated=time.time()))
                time.sleep(config['heartbeat_seconds']);continue
        atomic_json(status,dict(status='waiting_for_completed_scan',updated=time.time()))
        time.sleep(config['heartbeat_seconds'])
    result=json.loads((output/'summary.json').read_text())
    if (result['status']!='complete' or result['input_hashes_found_in_NR']+result['input_hashes_absent_from_NR']!=result['input_hashes'] or
        fingerprint(Path(result['representatives']['path']))!=result['representatives']):raise ValueError('NR summary verification failed')
    result['classification_rules']=dict(categories=config['categories'],anchors=config['taxonomy']['anchors'],
        plants=config['taxonomy']['plant_definition'],protists='Remaining classified Eukaryota outside Animals/Plants/Fungi; generic unresolved and broad ancestral taxa remain Unclassified',
        multiple_classifications='Count a hash once per applicable category; retain one accession per outside-input hash/category pair')
    atomic_json(status,dict(status='publishing',updated=time.time()))
    try:publish(config,result)
    except Exception as error:
        atomic_json(status,dict(status='publication_pending',error=str(error),updated=time.time()));raise
    atomic_json(status,dict(status='published',updated=time.time()))


if __name__=='__main__':main()
