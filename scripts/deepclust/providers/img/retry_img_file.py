#!/usr/bin/env python3
"""Retry one queued JGI source file, verifying and reusing the shared cache."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import json
from pathlib import Path
import time

from scripts.deepclust.common.script_config import ArgumentParser,source_setting
from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.providers.img.manage_img_restoration import authenticate,connection
from scripts.deepclust.common.nucleotide_common import now,write_json


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--token-file',type=Path,required=True)
    parser.add_argument('--file-id',required=True)
    parser.add_argument('--receipt',type=Path,required=True)
    parser.add_argument('--acquisition-mode',choices=['whole_project'],required=True)
    args=parser.parse_args();started=time.monotonic()
    result=dict(started=now(),file_id=args.file_id,status='starting')
    write_json(args.receipt,result)
    db=connection(args.root)
    row=db.execute('SELECT metadata FROM files WHERE file_id=?',(args.file_id,)).fetchone()
    if row is None:raise SystemExit('Requested file is absent from the existing queue')
    metadata=json.loads(row[0]);result['file_name']=metadata['file_name']
    print(now(),'RETRY',metadata['file_name'],flush=True)
    try:
        cache=ProjectCache(args.root)
        version,path,reused=cache.fetch(metadata['project_key'],args.file_id,
            source_setting(__file__,'download_base_url')+args.file_id+'/',
            metadata['file_name'],metadata['role'],metadata['bytes'],metadata['md5'],
            auth_headers=authenticate(args.token_file),acquisition_mode=args.acquisition_mode,
            jgi_context=metadata)
        db.execute("UPDATE files SET state='cached',version=?,error='',updated=? WHERE file_id=?",(version,time.time(),args.file_id));db.commit()
        result.update(status='verified_cached',bytes=metadata['bytes'],md5=metadata['md5'],
                      version=version,path=str(path),reused=reused)
        print(now(),'VERIFIED_CACHED',metadata['file_name'],flush=True)
        # The main worker indexes the shared project; keep this probe to one transfer.
    except Exception as error:
        result.update(status='failed',error_type=type(error).__name__,
                      http_status=getattr(getattr(error,'response',None),'status_code',None))
        print(now(),'FAILED',result['error_type'],result['http_status'],flush=True)
    finally:
        result.update(finished=now(),elapsed_seconds=round(time.monotonic()-started,3))
        write_json(args.receipt,result);db.close()
    if result['status']=='failed':raise SystemExit(1)


if __name__=='__main__':main()
