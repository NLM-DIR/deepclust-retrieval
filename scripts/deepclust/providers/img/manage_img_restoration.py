#!/usr/bin/env python3
"""Register, track, and cache the exact files in a prepared IMG download plan."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time
import urllib.parse

import requests

from scripts.deepclust.providers.img.img_file_selection import select_project_files
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.nucleotide_common import now,write_json


def prepare_cached_plan_pair(cache, project, queue):
    """Verify the exact cached source pair enrolled in this queue; do not index genes."""
    candidates=[]
    for identifier,metadata,version in queue.execute("SELECT file_id,metadata,version FROM files WHERE state='cached'"):
        item=json.loads(metadata)
        if item['project_key']==project and item['role'] in ('gff','nucleotide'):
            candidates.append(dict(item,file_id=identifier,version_key=version,file_status='RESTORED'))
    if not all(any(f['role']==role for f in candidates) for role in ('gff','nucleotide')):
        return False
    selected=select_project_files(candidates)
    versions={f['role']:f['version_key'] for f in selected}
    return cache.prepare_sources(project,versions)


def authenticate(path):
    os.chmod(path,0o600)
    token=path.read_text().strip()
    if not token or '\n' in token:raise ValueError('Invalid token file format')
    return {'Authorization':token if token.startswith('Bearer ') else 'Bearer '+token,'Accept':'application/json'}


def connection(root):
    with (root/'restoration_queue.init.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        db=sqlite3.connect(root/'restoration_queue.sqlite',timeout=120)
        db.execute('PRAGMA journal_mode=WAL')
        db.executescript('''
          CREATE TABLE IF NOT EXISTS requests(key TEXT PRIMARY KEY,payload TEXT,status_url TEXT,state TEXT,response TEXT,updated REAL);
          CREATE TABLE IF NOT EXISTS files(file_id TEXT PRIMARY KEY,metadata TEXT,state TEXT,version TEXT,error TEXT,updated REAL);
        ''')
        db.commit();return db


def snapshot(db,root,component,state):
    result=dict(updated=now(),component=component,state=state,
                files=dict(db.execute('SELECT state,COUNT(*) FROM files GROUP BY state').fetchall()),
                requests=dict(db.execute('SELECT state,COUNT(*) FROM requests GROUP BY state').fetchall()))
    write_json(root/(component+'_status.json'),result);print(json.dumps(result),flush=True)


def json_request(session,method,url,**kwargs):
    parsed=urllib.parse.urlparse(url)
    if parsed.scheme!='https' or parsed.netloc not in ['files.jgi.doe.gov','files-download.jgi.doe.gov']:
        raise ValueError('Untrusted authenticated API URL')
    response=session.request(method,url,timeout=(15,90),allow_redirects=False,**kwargs)
    if response.status_code in [401,403]:raise PermissionError('JGI authentication rejected (HTTP %s)'%response.status_code)
    response.raise_for_status()
    if 300<=response.status_code<400:raise ValueError('Unexpected authenticated redirect')
    return response.json()



class RestorationCapacityUnavailable(RuntimeError):
    pass


def check_restoration_capacity(session, required_bytes):
    """Use the same live capacity gate as JGI's browser; unknown is not zero."""
    result=json_request(session,'GET',source_setting(__file__,'capacity_url'))
    values={}
    for name in ['available_disk_space','daily_disk_remaining']:
        value=result.get(name)
        if isinstance(value,bool) or not isinstance(value,(int,float)) or value<0:
            raise ValueError('JGI capacity response lacks a valid '+name)
        values[name]=value
    if values['available_disk_space']<required_bytes:
        raise RestorationCapacityUnavailable('JGI staging capacity insufficient: available_disk_space='+str(values['available_disk_space'])+', requested_bytes='+str(required_bytes)+', daily_disk_remaining='+str(values['daily_disk_remaining']))
    if values['daily_disk_remaining']<required_bytes:
        raise RestorationCapacityUnavailable('JGI daily restoration quota insufficient: remaining='+str(values['daily_disk_remaining'])+', requested_bytes='+str(required_bytes))
    return values


def restore(args,db,session):
    plan=json.loads((args.root/'download_plan.json').read_text())
    for file in plan['files']:
        state='ready' if file['file_status']=='RESTORED' else 'awaiting_restoration'
        db.execute('INSERT OR IGNORE INTO files VALUES (?,?,?,?,?,?)',(file['file_id'],json.dumps(file),state,'','',time.time()))
    db.commit()
    locally_cached={r[0] for r in db.execute("SELECT file_id FROM files WHERE state='cached'")}
    accepted=set(locally_cached)
    for (payload,) in db.execute("SELECT payload FROM requests WHERE state IN ('registered','ready')"):
        for group in json.loads(payload)['ids'].values():accepted.update(group['file_ids'])
    unregistered=[f for f in plan['files'] if f['file_status']!='RESTORED' and f['file_id'] not in accepted]
    if unregistered:check_restoration_capacity(session,sum(f['bytes'] for f in unregistered))
    uncertain=db.execute("SELECT COUNT(*) FROM requests WHERE state IN ('submitting','submission_uncertain')").fetchone()[0]
    if uncertain:raise RuntimeError('Prior submission outcome is uncertain; inspect authenticated request history before retrying')
    issued=set(locally_cached)
    for (payload,) in db.execute("SELECT payload FROM requests WHERE state NOT IN ('rejected','auth_required')"):
        for group in json.loads(payload)['ids'].values():issued.update(group['file_ids'])
    files=[file for file in plan['files'] if file['file_status']!='RESTORED' and file['file_id'] not in issued]
    for offset in range(0,len(files),20):
        selected=files[offset:offset+20];groups={}
        for file in selected:
            if not file['organism_id']:raise ValueError('Missing validated API grouping context')
            group=groups.setdefault(file['organism_id'],dict(file_ids=[],top_hit=file['top_hit']))
            group['file_ids'].append(file['file_id'])
        payload=dict(ids=groups,send_mail=False,api_version='2')
        encoded=json.dumps(payload,sort_keys=True);key=hashlib.sha256(encoded.encode()).hexdigest()
        db.execute('INSERT OR REPLACE INTO requests VALUES (?,?,?,?,?,?)',(key,encoded,'','submitting','{}',time.time()));db.commit()
        try:
            result=json_request(session,'POST','https://files.jgi.doe.gov/request_archived_files/',json=payload)
            url=result.get('request_status_url')
            if not url:raise RuntimeError('Successful submission did not include request_status_url; reconcile request history')
            url=urllib.parse.urljoin('https://files.jgi.doe.gov/',url)
            if urllib.parse.urlparse(url).netloc!='files.jgi.doe.gov':raise ValueError('Invalid restoration status host')
            db.execute('UPDATE requests SET status_url=?,state=?,response=?,updated=? WHERE key=?',
                       (url,'registered',json.dumps(result),time.time(),key));db.commit()
            print(now(),'REGISTERED',url,'files',len(selected),flush=True)
        except Exception as error:
            state='auth_required' if isinstance(error,PermissionError) else 'submission_uncertain'
            db.execute('UPDATE requests SET state=?,updated=? WHERE key=?',(state,time.time(),key));db.commit();raise
        time.sleep(2)
    deadline=time.monotonic()+args.max_wait_hours*3600
    failures=0
    while True:
        try:
            session.headers.update(authenticate(args.token_file))
            for key,payload,url in db.execute("SELECT key,payload,status_url FROM requests WHERE state='registered'").fetchall():
                result=json_request(session,'GET',url)
                state=str(result.get('status','')).lower()
                if state in ['failed','error','expired']:raise RuntimeError('Restoration request reported '+state+': '+url)
                if state=='ready':
                    expected={f for g in json.loads(payload)['ids'].values() for f in g['file_ids']}
                    for identifier in expected:
                        db.execute("UPDATE files SET state='ready',updated=? WHERE file_id=? AND state='awaiting_restoration'",(time.time(),identifier))
                    db.execute("UPDATE requests SET state='ready',response=?,updated=? WHERE key=?",(json.dumps(result),time.time(),key));db.commit()
            failures=0
        except PermissionError:
            snapshot(db,args.root,'restoration','authentication_required')
            if not args.watch:raise
            if time.monotonic()>=deadline:return
            time.sleep(args.poll_seconds)
            continue
        except requests.RequestException as error:
            failures+=1
            status=getattr(getattr(error,'response',None),'status_code',None)
            if status is not None and status not in [408,429] and status<500:raise
            snapshot(db,args.root,'restoration','waiting_for_network')
            if not args.watch or time.monotonic()>=deadline:raise
            time.sleep(args.poll_seconds)
            continue
        snapshot(db,args.root,'restoration','waiting')
        if db.execute("SELECT COUNT(*) FROM requests WHERE state='registered'").fetchone()[0]==0:
            snapshot(db,args.root,'restoration','all_registered_requests_ready');return
        if not args.watch:return
        if time.monotonic()>=deadline:
            snapshot(db,args.root,'restoration','waiting_timeout');return
        time.sleep(args.poll_seconds)


def download_candidates(db,retry_seconds,deadline,revisit=True):
    """Recheck eligibility between transfers; share turns between retries and new files."""
    prefer_retry=True
    attempted=set()
    while time.monotonic()<deadline:
        rows=db.execute("SELECT file_id,metadata FROM files WHERE state='ready' OR (state='retry_wait' AND updated<=?) ORDER BY CASE WHEN state=? THEN 0 ELSE 1 END,updated",
                        (time.time()-retry_seconds,'retry_wait' if prefer_retry else 'ready')).fetchall()
        candidate=next((row for row in rows if revisit or row[0] not in attempted),None)
        if candidate is None:return
        attempted.add(candidate[0])
        yield candidate
        prefer_retry=not prefer_retry


def download(args,db,headers):
    cache=ProjectCache(args.root);last=0;deadline=time.monotonic()+args.max_wait_hours*3600
    consecutive_failures=0
    while True:
        if db.execute('SELECT COUNT(*) FROM files').fetchone()[0]==0 and args.watch:
            if time.monotonic()>=deadline:
                snapshot(db,args.root,'download','queue_initialization_timeout');return
            time.sleep(args.poll_seconds);continue
        for identifier,metadata in download_candidates(db,args.retry_seconds,deadline,revisit=args.watch):
            file=json.loads(metadata)
            transient_failure=False
            time.sleep(max(0,last+30-time.monotonic()));last=time.monotonic()
            try:
                headers=authenticate(args.token_file)
                prior_state=db.execute('SELECT state FROM files WHERE file_id=?',(identifier,)).fetchone()[0]
                print(now(),'DOWNLOAD_ATTEMPT',file['file_name'],'previous_state',prior_state,flush=True)
                version,path,reused=cache.fetch(file['project_key'],identifier,
                  'https://files-download.jgi.doe.gov/download_files/'+identifier+'/',
                  file['file_name'],file['role'],file['bytes'],file['md5'],auth_headers=headers,
                  acquisition_mode=args.acquisition_mode,jgi_context=file)
                db.execute("UPDATE files SET state='cached',version=?,updated=? WHERE file_id=?",(version,time.time(),identifier));db.commit()
                print(now(),'CACHED',file['file_name'],'bytes',file['bytes'],'reused',reused,flush=True)
                if file['role']=='bundle':
                    try:cache.unpack_bundle(file['project_key'],version)
                    except Exception as error:
                        db.execute('UPDATE files SET error=? WHERE file_id=?',('bundle_sources: '+str(error),identifier));db.commit()
                else:
                    try:prepare_cached_plan_pair(cache,file['project_key'],db)
                    except Exception as error:
                        db.execute('UPDATE files SET error=? WHERE file_id=?',('project_sources: '+str(error),identifier));db.commit()

            except requests.HTTPError as error:
                if error.response.status_code in [401,403]:
                    snapshot(db,args.root,'download','authentication_required')
                    if not args.watch:raise PermissionError('JGI download authentication rejected')
                    break
                state='retry_wait' if error.response.status_code in (408,429) or error.response.status_code>=500 else 'download_error'
                transient_failure=state=='retry_wait'
                db.execute("UPDATE files SET state=?,error=?,updated=? WHERE file_id=?",(state,str(error),time.time(),identifier));db.commit()
            except requests.RequestException as error:
                transient_failure=True
                db.execute("UPDATE files SET state='retry_wait',error=?,updated=? WHERE file_id=?",(type(error).__name__,time.time(),identifier));db.commit()
            except Exception as error:
                db.execute("UPDATE files SET state='download_error',error=?,updated=? WHERE file_id=?",(repr(error),time.time(),identifier));db.commit()
            snapshot(db,args.root,'download','running')
            consecutive_failures=consecutive_failures+1 if transient_failure else 0
            if args.watch and consecutive_failures>=args.failure_backoff_after:
                snapshot(db,args.root,'download','service_backoff')
                print(now(),'SERVICE_BACKOFF','seconds',args.failure_backoff_seconds,
                      'consecutive_failures',consecutive_failures,flush=True)
                time.sleep(max(0,min(args.failure_backoff_seconds,deadline-time.monotonic())))
                consecutive_failures=0
        pending=db.execute("SELECT COUNT(*) FROM files WHERE state IN ('ready','awaiting_restoration','retry_wait')").fetchone()[0]
        if not pending:
            snapshot(db,args.root,'download','finished');return
        if not args.watch:return
        if time.monotonic()>=deadline:
            snapshot(db,args.root,'download','waiting_timeout');return
        time.sleep(args.poll_seconds)


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('command',choices=['restore','download','status'])
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--token-file',type=Path)
    parser.add_argument('--watch',action='store_true')
    parser.add_argument('--poll-seconds',type=int,default=default_value(__file__, 'poll_seconds'))
    parser.add_argument('--max-wait-hours',type=float,default=default_value(__file__, 'max_wait_hours'))
    parser.add_argument('--retry-seconds',type=float,default=default_value(__file__, 'retry_seconds'))
    parser.add_argument('--failure-backoff-after',type=int,default=default_value(__file__, 'failure_backoff_after'))
    parser.add_argument('--failure-backoff-seconds',type=float,default=default_value(__file__, 'failure_backoff_seconds'))
    parser.add_argument('--acquisition-mode',choices=['scaffold_only','whole_project'],
                        default=default_value(__file__, 'acquisition_mode'),
                        help='Whole-project files are opt-in; use only when explicitly requested')
    args=parser.parse_args()
    if args.failure_backoff_after<1 or args.failure_backoff_seconds<=0:
        parser.error('Failure backoff count and seconds must be positive')
    if args.command!='status' and args.acquisition_mode!='whole_project':
        parser.error('Whole-project restoration/download is disabled in scaffold_only mode; use img_scaffold_retrieval.py')
    db=connection(args.root)
    if args.command=='status':snapshot(db,args.root,'queue','status');return
    if args.token_file is None:parser.error('--token-file is required for restore/download')
    headers=authenticate(args.token_file)
    session=requests.Session();session.headers.update(headers)
    try:
        if args.command=='restore':restore(args,db,session)
        else:download(args,db,headers)
    except PermissionError:
        snapshot(db,args.root,args.command,'authentication_required');raise SystemExit('JGI authentication rejected; update the token file and resume')
    except Exception:
        snapshot(db,args.root,args.command,'error');raise


if __name__=='__main__':main()
