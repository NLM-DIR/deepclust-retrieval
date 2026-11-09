#!/usr/bin/env python3
"""Cache checksum-pinned MGnify legacy TSVs and scan exact protein IDs."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

import requests

from img_project_cache import ProjectCache
from cache_http_ranges import cache as cache_ranges
from nucleotide_common import now,write_json
from script_config import ArgumentParser


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ['config','cache','ids','output','scanner']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();config=json.loads(args.config.read_text());args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        cache=ProjectCache(args.cache);project=cache.project(config['release'],metadata=dict(provider='MGnify',release=config['release']))
        for item in config['files']:
            print(json.dumps(dict(updated=now(),stage='caching_legacy_metadata',file=item['name'],bytes=item['bytes'])),flush=True)
            if 'range_download' in config:
                settings=dict(config['range_download'],url=item['url'],name=item['name'],bytes=item['bytes'],md5=item['md5'])
                path=cache_ranges(settings,args.cache/'range_objects'/item['name'],Path(item['seed_prefix']) if item.get('seed_prefix') else None)
                version=item['md5'];reused=False
            else:
                for attempt in range(config['attempts']):
                    try:
                        version,path,reused=cache.fetch(project,item['url'],item['url'],item['name'],'metadata',item['bytes'],item['md5']);break
                    except requests.RequestException:
                        if attempt+1==config['attempts']:raise
                        time.sleep(config['retry_seconds'])
            output=args.output/(item['name']+'.matches.tsv');receipt=args.output/(item['name']+'.scan.json')
            command=[str(args.scanner),str(path),str(args.ids),str(output),str(receipt),str(config['progress_seconds'])]
            subprocess.run(command,check=True)
            result=dict(completed=now(),release=config['release'],source=item,cached_path=str(path),version=version,reused=reused,scan=json.loads(receipt.read_text()),ids_sha256=hashlib.sha256(args.ids.read_bytes()).hexdigest(),scanner_sha256=hashlib.sha256(args.scanner.read_bytes()).hexdigest())
            write_json(args.output/(item['name']+'.complete.json'),result);print(json.dumps(result),flush=True)


if __name__=='__main__':main()
