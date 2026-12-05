#!/usr/bin/env python3
"""Renew an authorized JGI OAuth session and atomically publish its access token."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import base64
import fcntl
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time

import requests
from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting


class LoginRequired(Exception):
    pass


def access_token(text):
    """Extract only the access credential from JSON, a bare token, or a Bearer line."""
    value = text.strip()
    if value.startswith('{'):
        try:
            document = json.loads(value)
        except ValueError:
            raise ValueError('Invalid JGI OAuth JSON') from None
        value = document.get('access_token')
        if str(document.get('token_type', 'Bearer')).lower() != 'bearer':
            raise ValueError('Unsupported JGI OAuth token type')
    elif value.lower().startswith('bearer '):
        value = value[7:]
    if not isinstance(value, str) or not value or any(not 33 <= ord(c) <= 126 for c in value):
        raise ValueError('Invalid JGI access token')
    return value


def claims(token):
    try:
        return json.loads(base64.urlsafe_b64decode(token.split('.')[1]+'==='))
    except Exception:
        raise ValueError('Malformed access token') from None


def validate(bundle):
    if not isinstance(bundle,dict) or not isinstance(bundle.get('refresh_token'),str) or not bundle.get('refresh_token'):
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


def fingerprint(*paths):
    """Private content fingerprints; never emit credentials or their digests."""
    return tuple(hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None for p in paths)


def import_response(source,state_file,token_file,expected_email=None):
    """Activate each fresh upload once, without reverting a rotated session."""
    if not source.exists():return 'upload_missing'
    raw=source.read_bytes();digest=hashlib.sha256(raw).hexdigest()
    receipt=Path(str(state_file)+'.imported.json')
    if receipt.exists() and json.loads(receipt.read_text()).get('sha256')==digest:
        return 'unchanged'
    bundle=json.loads(raw);incoming=validate(bundle)
    if incoming['exp']<=time.time():raise ValueError('Uploaded access token expired')
    current=None;current_bundle={}
    if state_file.exists():
        try:
            current_bundle=json.loads(state_file.read_text());current=validate(current_bundle)
        except ValueError:current_bundle={}
    previous = token_file.read_text() if token_file.exists() else ''
    if previous.lstrip().startswith('{'):
        active = json.loads(previous)
        active_claims = validate(active)
        if current is None or active_claims.get('iat',active_claims['exp']) >= current.get('iat',current['exp']):
            current, current_bundle = active_claims, active
    # Uploaded responses survive refresh rotation. A restart must not restore them.
    newer=current is None or incoming.get('iat',incoming['exp'])>current.get('iat',current['exp'])
    identical=current_bundle.get('access_token')==bundle['access_token']
    if not newer and not identical:return 'older_upload_ignored'
    if expected_email:
        with requests.get(source_setting(__file__,'profile_url'),
                          headers={'Authorization':'Bearer '+bundle['access_token'],'Accept':'application/json'},
                          timeout=tuple(default_value(__file__,'timeout')),allow_redirects=False) as response:
            if response.status_code!=200:raise requests.RequestException('JGI login validation failed')
            if response.json().get('email_address')!=expected_email:
                raise ValueError('Uploaded login belongs to a different account')
    json_output = token_file == state_file or previous.lstrip().startswith('{')
    if newer or not previous or access_token(previous)!=bundle['access_token']:
        secret_write(state_file,json.dumps(bundle)+'\n')
        if token_file != state_file:
            secret_write(token_file,(json.dumps(bundle) if json_output else bundle['access_token'])+'\n')
    secret_write(receipt,json.dumps(dict(sha256=digest,processed_at=time.time(),expires_at=incoming['exp']))+'\n')
    return 'activated' if newer else 'already_active'


def renew(state_file,token_file,margin,force=False):
    state_file=Path(state_file);token_file=Path(token_file)
    previous = token_file.read_text() if token_file.exists() else ''
    json_output = previous.lstrip().startswith('{')
    if json_output:
        bundle = json.loads(previous)
        os.chmod(token_file, 0o600)
    else:
        os.chmod(state_file, 0o600)
        bundle = json.loads(state_file.read_text())
    c = validate(bundle)
    existing = access_token(previous) if previous else None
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
        bundle = new
    current = token_file.read_text() if token_file.exists() else ''
    if current != previous:
        raise LoginRequired('Credential changed during renewal; manual replacement preserved')
    serialized = json.dumps(bundle)+'\n'
    if state_file == token_file:
        if json.loads(previous) != bundle:
            secret_write(token_file, serialized)
    else:
        if not state_file.exists() or json.loads(state_file.read_text()) != bundle:
            secret_write(state_file, serialized)
        if json_output:
            if json.loads(previous) != bundle:
                secret_write(token_file, serialized)
        elif existing != bundle['access_token']:
            secret_write(token_file, bundle['access_token']+'\n')
    return c['exp']


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--state-file',type=Path,required=True,help='Private OAuth response containing access_token and refresh_token')
    parser.add_argument('--token-file',type=Path,required=True,help='Existing downloader token destination')
    parser.add_argument('--import-response',type=Path,help='Private login response; continuously checked for replacements in watch mode')
    parser.add_argument('--watch',action='store_true')
    parser.add_argument('--expected-email',help='Require this authenticated JGI profile before activating an upload')
    parser.add_argument('--force',action='store_true',help='Renew immediately instead of waiting until expiry margin')
    for option in ['margin_seconds','poll_seconds','retry_seconds']:
        parser.add_argument('--'+option.replace('_','-'),type=float,default=default_value(__file__,option))
    args=parser.parse_args()
    args.state_file = args.state_file.resolve()
    args.token_file = args.token_file.resolve()
    if args.import_response and args.import_response.resolve() in (args.state_file.resolve(),args.token_file.resolve()):
        parser.error('Upload path must differ from active credential paths')
    if min(args.margin_seconds,args.poll_seconds,args.retry_seconds)<=0:parser.error('Time settings must be positive')
    lock_path=Path(str(args.state_file)+'.lock')
    with lock_path.open('a') as lock:
        os.chmod(lock_path,0o600)
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        force=args.force
        blocked=None
        last_event=None
        def report(state,**fields):
            nonlocal last_event
            event=dict(state=state,**fields)
            if event!=last_event:
                print(json.dumps(dict(time=time.time(),**event)),flush=True);last_event=event
        while True:
            if args.import_response:
                try:
                    result=import_response(args.import_response,args.state_file,args.token_file,args.expected_email)
                    if result=='activated':
                        blocked=None;report('credentials_activated')
                except (ValueError,OSError,TypeError):
                    # A browser may still be writing the upload. Retain working credentials.
                    report('invalid_upload_retained_credentials')
                    if not args.watch:parser.exit(2,'Invalid or inaccessible login response; original credentials retained.\n')
                except requests.RequestException:
                    report('upload_validation_retry')
                    if not args.watch:parser.exit(1,'Could not validate uploaded credentials with JGI.\n')
            try:
                current_fingerprint=fingerprint(args.state_file,args.token_file)
                if blocked==current_fingerprint:
                    time.sleep(args.poll_seconds);continue
                expiry=renew(args.state_file,args.token_file,args.margin_seconds,force)
                force=False
                report('valid',expires_at=expiry)
            except LoginRequired as error:
                if not args.watch:parser.exit(2,str(error)+'\n')
                blocked=fingerprint(args.state_file,args.token_file)
                report('waiting_for_login',reason=str(error))
                time.sleep(args.poll_seconds);continue
            except requests.RequestException:
                report('renewal_network_retry')
                if not args.watch:parser.exit(1)
                time.sleep(args.retry_seconds);continue
            except (ValueError,OSError,TypeError):
                if not args.watch:parser.exit(2,'Invalid or inaccessible OAuth state; original credentials retained.\n')
                report('waiting_for_valid_credentials')
                time.sleep(args.poll_seconds);continue
            if not args.watch:return
            current=json.loads(args.state_file.read_text())
            deadline=renewal_deadline(current,validate(current))
            time.sleep(min(args.poll_seconds,max(1,deadline-time.time()-args.margin_seconds)))


if __name__=='__main__':main()
