"""Retrieve a known JGI file through the official grouped ZIP download endpoint."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from pathlib import Path
import os
import shutil
import urllib.parse
import zipfile

import requests

from scripts.deepclust.common.script_config import default_value, source_setting


def download_member(metadata, target, headers):
    """Write only the exact expected member; the caller validates its source hash."""
    endpoint=source_setting(__file__,'endpoint')
    parsed=urllib.parse.urlsplit(endpoint)
    if parsed.scheme!='https' or parsed.netloc!='files-download.jgi.doe.gov':
        raise ValueError('Unexpected authenticated ZIP download endpoint')
    archive=Path(str(target)+'.jgi.zip')
    partial=Path(str(archive)+'.partial')
    payload=dict(ids={metadata['organism_id']:dict(file_ids=[metadata['file_id']],
                 top_hit=metadata['top_hit'])},api_version='2',send_mail=False)
    if not archive.exists():
        with requests.post(endpoint,json=payload,headers=headers,stream=True,
                           timeout=tuple(default_value(__file__,'timeout')),
                           allow_redirects=False) as response:
            response.raise_for_status()
            if response.status_code!=200 or 'zip' not in response.headers.get('Content-Type','').lower():
                raise ValueError('Expected a complete ZIP response from grouped JGI download')
            with partial.open('wb') as out:
                for chunk in response.iter_content(default_value(__file__,'chunk_bytes')):
                    if chunk:out.write(chunk)
                out.flush();os.fsync(out.fileno())
        if not zipfile.is_zipfile(partial):
            raise ValueError('Grouped JGI ZIP transfer is incomplete or invalid')
        partial.replace(archive)
    with zipfile.ZipFile(archive) as source:
        members=[m for m in source.infolist() if not m.is_dir()
                 and Path(m.filename).name==metadata['file_name']]
        if len(members)!=1 or members[0].file_size!=metadata['bytes']:
            raise ValueError('ZIP member missing, ambiguous, or different from source size')
        # Do not extract provider paths; copy just the validated requested member.
        with source.open(members[0]) as inp,Path(target).open('wb') as out:
            shutil.copyfileobj(inp,out,default_value(__file__,'chunk_bytes'))
            out.flush();os.fsync(out.fileno())
    return archive
