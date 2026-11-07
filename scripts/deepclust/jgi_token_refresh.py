#!/usr/bin/env python3
"""Renew an authorized JGI OAuth session and atomically publish its access token."""
import base64
import fcntl
import json
import os
from pathlib import Path
import tempfile
import time

import requests
from script_config import ArgumentParser, default_value, source_setting


class LoginRequired(Exception):
    pass


def claims(token):
    try:
        return json.loads(base64.urlsafe_b64decode(token.split('.')[1]+'==='))
    except Exception:
        raise ValueError('Malformed access token') from None


def validate(bundle):
    if not isinstance(bundle,dict) or not bundle.get('refresh_token'):
        raise ValueError('A token response containing refresh_token is required')
    c=claims(bundle.get('access_token',''))
    if c.get('iss')!=source_setting(__file__,'issuer') or c.get('azp')!=source_setting(__file__,'client_id'):
        raise ValueError('Token issuer or client differs from configured JGI session')
    if not isinstance(c.get('exp'),(int,float)):
        raise ValueError('Access token expiry missing')
    return c


def secret_write(path,text):
    path=Path(path)
    descriptor,temporary=tempfile.mkstemp(prefix='.'+path.name+'.',dir=path.parent)
    try:
        with os.fdopen(descriptor,'w') as out:
            out.write(text);out.flush();os.fsync(out.fileno())
        os.replace(temporary,path)
    finally:
        if os.path.exists(temporary):os.unlink(temporary)


def renewal_deadline(bundle,c):
    # JGI's refresh token can expire before its access token (8h versus 12h).
    # Renew against the earlier deadline, including after every token rotation.
    try:
        expiry=claims(bundle['refresh_token']).get('exp')
    except ValueError:
        expiry=None
    return min(c['exp'],expiry) if isinstance(expiry,(int,float)) and expiry>0 else c['exp']


def renew(state_file,token_file,margin,force=False):
    state_file=Path(state_file);token_file=Path(token_file)
    os.chmod(state_file,0o600)
    bundle=json.loads(state_file.read_text());c=validate(bundle)
    existing=token_file.read_text().strip().removeprefix('Bearer ') if token_file.exists() else None
    if existing is not None and existing!=bundle['access_token'] and not force:
        raise LoginRequired('Access token changed outside renewal worker; matching OAuth state is required before renewal can resume')
    if force or renewal_deadline(bundle,c)<=time.time()+margin:
        try:
            with requests.post(source_setting(__file__,'token_endpoint'),
                               data=dict(grant_type='refresh_token',client_id=source_setting(__file__,'client_id'),
                                         refresh_token=bundle['refresh_token']),
                               timeout=tuple(default_value(__file__,'timeout')),allow_redirects=False) as response:
                if response.status_code in (400,401,403):
                    # Never log the provider response: it may contain session credentials.
                    raise LoginRequired('JGI rejected session renewal; a new authorized login is required')
                if response.status_code!=200:
                    raise requests.RequestException('JGI renewal HTTP '+str(response.status_code))
                new=response.json()
        except requests.RequestException:
            raise requests.RequestException('JGI renewal network/server failure') from None
        # Some OAuth servers keep the same refresh token rather than rotating it.
        new.setdefault('refresh_token',bundle['refresh_token'])
        c=validate(new)
        if c['exp']<=time.time():raise ValueError('Provider returned an expired access token')
        # Persist a rotated refresh token first; a restart can republish access_token.
        secret_write(state_file,json.dumps(new)+'\n');bundle=new
    if existing!=bundle['access_token']:
        current=token_file.read_text().strip().removeprefix('Bearer ') if token_file.exists() else None
        if current!=existing:
            raise LoginRequired('Access token changed during renewal; manual replacement preserved')
        secret_write(token_file,bundle['access_token']+'\n')
    return c['exp']


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--state-file',type=Path,required=True,help='Private OAuth response containing access_token and refresh_token')
    parser.add_argument('--token-file',type=Path,required=True,help='Existing downloader token destination')
    parser.add_argument('--import-response',type=Path,help='One-time private token response exported from an authorized login')
    parser.add_argument('--watch',action='store_true')
    parser.add_argument('--force',action='store_true',help='Renew immediately instead of waiting until expiry margin')
    for option in ['margin_seconds','poll_seconds','retry_seconds']:
        parser.add_argument('--'+option.replace('_','-'),type=float,default=default_value(__file__,option))
    args=parser.parse_args()
    if args.state_file.resolve()==args.token_file.resolve():parser.error('State and access-token paths must differ')
    if min(args.margin_seconds,args.poll_seconds,args.retry_seconds)<=0:parser.error('Time settings must be positive')
    lock_path=Path(str(args.state_file)+'.lock')
    with lock_path.open('a') as lock:
        os.chmod(lock_path,0o600)
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args.import_response:
            bundle=json.loads(args.import_response.read_text());validate(bundle)
            secret_write(args.state_file,json.dumps(bundle)+'\n')
            # Explicit import authorizes replacing both parts of the saved session.
            secret_write(args.token_file,bundle['access_token']+'\n')
        if not args.state_file.exists():parser.exit(2,'One-time OAuth response with refresh_token is required; access token alone cannot renew itself.\n')
        force=args.force
        while True:
            try:
                expiry=renew(args.state_file,args.token_file,args.margin_seconds,force)
                force=False
                print(json.dumps(dict(state='valid',expires_at=expiry)),flush=True)
            except LoginRequired as error:parser.exit(2,str(error)+'\n')
            except requests.RequestException:
                print(json.dumps(dict(state='renewal_network_retry')),flush=True)
                if not args.watch:parser.exit(1)
                time.sleep(args.retry_seconds);continue
            except (ValueError,OSError):parser.exit(2,'Invalid or inaccessible OAuth state; original credentials retained.\n')
            if not args.watch:return
            current=json.loads(args.state_file.read_text())
            deadline=renewal_deadline(current,validate(current))
            time.sleep(min(args.poll_seconds,max(1,deadline-time.time()-args.margin_seconds)))


if __name__=='__main__':main()
