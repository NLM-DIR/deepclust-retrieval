#!/usr/bin/env python3
"""Prepare a pinned taxonomy classifier and the supplied missing-hash index."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
from array import array
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import time

import requests
from scripts.deepclust.hashing.hash_all_deepclust import atomic_json,fingerprint

ROOT=Path(__file__).resolve().parents[3]


def prepare_taxonomy(config):
    settings=config['taxonomy'];cache=Path(settings['cache_dir']);cache.mkdir(parents=True,exist_ok=True)
    source=Path(settings['source_dir']);source.mkdir(parents=True,exist_ok=True)
    lock=(cache/'.prepare.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    identity={k:v for k,v in settings.items() if k not in ('cache_dir','source_dir')}
    ready=cache/'ready.json'
    if ready.exists():
        saved=json.loads(ready.read_text())
        if saved['settings']!=identity:raise ValueError('Taxonomy rules changed; use a separate cache')
        if fingerprint(cache/'taxid_category.uint8')!=saved['lookup']:raise ValueError('Taxonomy lookup changed')
        return saved
    archive=source/'taxdump.tar.gz';download=source/'download.json'
    if not download.exists():
        checksum=requests.get(settings['md5_url'],timeout=config['request_timeout']);checksum.raise_for_status()
        expected=checksum.text.split()[0]
        if len(expected)!=32 or any(c not in '0123456789abcdef' for c in expected):raise ValueError('Invalid taxonomy MD5')
        for attempt in range(config['download_attempts']):
            try:
                md5=hashlib.md5();sha=hashlib.sha256();size=0
                with requests.get(settings['url'],stream=True,timeout=config['request_timeout']) as response:
                    response.raise_for_status();headers={k:response.headers.get(k) for k in ['ETag','Last-Modified','Content-Length']}
                    with archive.with_suffix('.gz.partial').open('wb') as out:
                        for block in response.iter_content(4<<20):out.write(block);md5.update(block);sha.update(block);size+=len(block)
                if md5.hexdigest()!=expected:raise ValueError('Taxonomy MD5 mismatch')
                archive.with_suffix('.gz.partial').replace(archive)
                atomic_json(download,dict(url=settings['url'],md5=expected,sha256=sha.hexdigest(),bytes=size,headers=headers,completed=time.time()));break
            except (requests.RequestException,ValueError):
                if attempt+1==config['download_attempts']:raise
                time.sleep(config['retry_seconds'])
    receipt=json.loads(download.read_text())
    if hashlib.file_digest(archive.open('rb'),'md5').hexdigest()!=receipt['md5']:raise ValueError('Cached taxonomy archive corrupt')
    wanted={'nodes.dmp','names.dmp','merged.dmp','delnodes.dmp'}
    with tarfile.open(archive,'r:gz') as tar:
        for member in tar:
            if member.name not in wanted:continue
            if not member.isfile():raise ValueError('Taxonomy member is not a regular file')
            if not (source/member.name).exists():
                target=source/member.name;partial=target.with_name(target.name+'.partial')
                with tar.extractfile(member) as stream,partial.open('wb') as out:shutil.copyfileobj(stream,out)
                partial.replace(target)
    for name in wanted:
        if not (source/name).exists():raise ValueError('Missing taxonomy member '+name)
    maximum=0
    for name in ['nodes.dmp','merged.dmp']:
        with (source/name).open('rb') as stream:
            for line in stream:maximum=max(maximum,int(line.split(b'|',1)[0]))
    if maximum>settings['max_taxid']:raise ValueError('Taxonomy ID limit exceeded')
    parents=array('I',[0])*(maximum+1);present=bytearray(maximum+1)
    with (source/'nodes.dmp').open('rb') as stream:
        for line in stream:
            fields=line.split(b'|');taxid=int(fields[0]);parent=int(fields[1]);parents[taxid]=parent;present[taxid]=1
    anchors={int(t):int(v['category']) for t,v in settings['anchors'].items()}
    ambiguous=set()
    for taxid in settings['major_eukaryote_taxids']:
        cursor=parents[taxid]
        while cursor not in ambiguous:
            ambiguous.add(cursor)
            if cursor==parents[cursor]:break
            cursor=parents[cursor]
    names={};excluded=set()
    with (source/'names.dmp').open('rb') as stream:
        for line in stream:
            fields=[x.strip() for x in line.split(b'|')]
            if fields[3]!=b'scientific name':continue
            taxid=int(fields[0]);name=fields[1].decode()
            if taxid in anchors:names[taxid]=name
            if taxid<=maximum and parents[taxid] in ambiguous and any(t in name.lower() for t in settings['unresolved_name_tokens']):excluded.add(taxid)
    for key,value in settings['anchors'].items():
        if names.get(int(key))!=value['name']:raise ValueError('Taxonomy anchor name mismatch: '+key)
    classes=bytearray(b'\xff')*(maximum+1);classes[0]=0;classes[1]=0
    for taxid,category in anchors.items():classes[taxid]=category
    for taxid in excluded:classes[taxid]=0
    for taxid in range(maximum+1):
        if classes[taxid]!=255:continue
        path=[];cursor=taxid
        while classes[cursor]==255:
            path.append(cursor)
            if not present[cursor]:classes[cursor]=0;break
            cursor=parents[cursor]
            if len(path)>settings['max_lineage_depth']:raise ValueError('Taxonomy cycle/depth exceeded')
        for node in path:classes[node]=classes[cursor]
    # A broad eukaryotic ancestor is not itself evidence of a protist. Its
    # specifically placed non-animal/plant/fungal descendants keep the remainder.
    for taxid in ambiguous:
        if taxid not in anchors or taxid==settings['eukaryota_taxid']:classes[taxid]=0
    merged={}
    with (source/'merged.dmp').open('rb') as stream:
        for line in stream:
            fields=line.split(b'|');merged[int(fields[0])]=int(fields[1])
    for old,new in merged.items():
        seen=set()
        while new in merged:
            if new in seen:raise ValueError('Merged taxonomy cycle')
            seen.add(new);new=merged[new]
        classes[old]=classes[new] if new<len(classes) else 0
    if any(x>7 for x in classes):raise ValueError('Invalid taxonomy class')
    lookup=cache/'taxid_category.uint8';lookup.write_bytes(classes)
    saved=dict(settings=identity,source=receipt,lookup=fingerprint(lookup),categories=config['categories'],
               excluded_generic_taxa=sorted(excluded),ambiguous_ancestor_taxids=sorted(ambiguous),completed=time.time())
    atomic_json(ready,saved);return saved


def prepare_index(config):
    output=Path(config['output_dir']);output.mkdir(parents=True,exist_ok=True);(output/'bin').mkdir(exist_ok=True)
    lock=(output/'.input_index.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    cpp=ROOT/'src/deepclust/nr_category_scan.cpp';helper=output/'bin/nr_category_scan'
    native_sha=hashlib.sha256(cpp.read_bytes()).hexdigest();native_receipt=helper.with_suffix('.json')
    if not native_receipt.exists() or json.loads(native_receipt.read_text())['source_sha256']!=native_sha:
        temporary=helper.with_name(helper.name+'.'+str(os.getpid()))
        subprocess.run([config['cxx'],'-O3','-std=c++17','-static-libstdc++','-static-libgcc',str(cpp),'-lcrypto','-lz','-o',str(temporary)],check=True)
        temporary.replace(helper);atomic_json(native_receipt,dict(source_sha256=native_sha,output=fingerprint(helper)))
    source=json.loads(Path(config['input_receipt']).read_text());input_file=Path(source['output']['path'])
    if source['input']['query']['input']['alphabet']!=20:raise ValueError('NR sequence matching requires native A20 hashes')
    if source['status']!='complete' or fingerprint(input_file)!=source['output']:raise ValueError('Input hash list is not verified complete')
    identity=dict(input=source['output'],unique_hashes=source['output_lines'],text_sha256=source['output_text_sha256'],prefix_bits=config['prefix_bits'],alphabet=20)
    directory=output/'input_index';ready=directory/'ready.json'
    if ready.exists():
        saved=json.loads(ready.read_text())
        if saved['identity']!=identity:raise ValueError('Input index identity changed')
        for name,expected in saved['files'].items():
            if fingerprint(directory/name)!=expected:raise ValueError('Input index file changed')
        return helper,saved
    building=output/'input_index.building'
    if building.exists():shutil.rmtree(building)
    building.mkdir();command=[v.replace('{input}',str(input_file)) for v in config['decoder_command']]
    with (output/'index_build.log').open('ab') as log:
        decoder=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log)
        builder=subprocess.Popen([str(helper),'build',str(building),str(config['prefix_bits'])],stdin=decoder.stdout,stdout=log,stderr=log);decoder.stdout.close()
        codes=[builder.wait(),decoder.wait()]
        if any(codes):raise RuntimeError('Input index build failed: '+str(codes))
    built=json.loads((building/'build.json').read_text())
    if built['unique_hashes']!=identity['unique_hashes'] or built['text_sha256']!=identity['text_sha256']:raise ValueError('Input index verification failed')
    if directory.exists():raise FileExistsError(directory)
    building.rename(directory)
    saved=dict(identity=identity,files={n:fingerprint(directory/n) for n in ['hashes.bin','prefix.u64']},native_source_sha256=hashlib.sha256(cpp.read_bytes()).hexdigest(),completed=time.time())
    atomic_json(ready,saved);return helper,saved


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();c=json.loads(a.config.read_text())
    print('Preparing pinned taxonomy',flush=True);prepare_taxonomy(c)
    print('Building/validating missing-hash index',flush=True);_,index=prepare_index(c)
    print(json.dumps(dict(status='ready',input_hashes=index['identity']['unique_hashes'])),flush=True)


if __name__=='__main__':main()
