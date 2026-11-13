#!/usr/bin/env python3
"""Build topic PDFs and a master directory from one canonical Markdown report."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def split_sections(text, entries):
    _,meta,body=text.split('---',2)
    headings={};fence=None;offset=0
    for line in body.splitlines(keepends=True):
        stripped=line.strip()
        if stripped.startswith(('```','~~~')):
            marker=stripped[:3]
            if fence is None:fence=marker
            elif fence==marker:fence=None
        if fence is None and re.match(r'^#{1,2} ',line):
            key=line.rstrip('\r\n')
            if key in headings:raise ValueError('Ambiguous heading: '+key)
            headings[key]=offset
        offset+=len(line)
    starts=[headings[e['start']] for e in entries]
    if starts!=sorted(set(starts)):raise ValueError('Sections must follow source order without overlap')
    if len({e['id'] for e in entries})!=len(entries):raise ValueError('Duplicate PDF identifier')
    parts=[]
    for i,(entry,start) in enumerate(zip(entries,starts)):
        end=starts[i+1] if i+1<len(starts) else len(body)
        chapter=body[start:end].strip();chapter=chapter.split('\n',1)[1] if '\n' in chapter else ''
        delta=len(entry['start'].split()[0])-1;normalized=[];fence=None
        for line in chapter.splitlines():
            stripped=line.strip()
            if stripped.startswith(('```','~~~')):
                marker=stripped[:3]
                if fence is None:fence=marker
                elif fence==marker:fence=None
            if fence is None and delta and re.match(r'^#{2,6} ',line):line=line[delta:]
            normalized.append(line)
        parts.append((entry,'# '+entry['title']+'\n\n'+'\n'.join(normalized)))
    intro=body[:starts[0]].split('<p><strong>Contents</strong></p>',1)[0].strip()
    return meta,intro,parts


def render(markdown, destination, source_dir, renderer, font_dir, pdfinfo):
    with tempfile.NamedTemporaryFile(mode='w',suffix='.md',prefix='.report-build-',dir=source_dir,delete=False) as handle:
        handle.write(markdown);path=Path(handle.name)
    try:
        result=subprocess.run([sys.executable,str(renderer),'--input',str(path),'--output',str(destination),'--font-dir',str(font_dir)],capture_output=True,text=True)
        if result.returncode:raise RuntimeError(result.stderr)
    finally:path.unlink(missing_ok=True)
    info=subprocess.check_output([str(pdfinfo),str(destination)],text=True)
    return int(re.search(r'^Pages:\s+(\d+)',info,re.M)[1])


def build(args):
    text=args.source.read_text();cfg=json.loads(args.config.read_text());meta,intro,parts=split_sections(text,cfg['sections'])
    args.output_dir.mkdir(parents=True,exist_ok=True);sections=args.output_dir/'sections';sections.mkdir(exist_ok=True)
    master_url=cfg['base_url'].rstrip('/')+'/project_report.pdf';results=[]
    with tempfile.TemporaryDirectory(prefix='.report-build-',dir=args.output_dir) as temporary:
        staging=Path(temporary)
        for entry,body in parts:
            name=entry['id']+'.pdf';destination=staging/name
            local_meta=re.sub(r'^title: .*$', 'title: '+json.dumps(entry['title']),meta,flags=re.M)
            content='---'+local_meta+'---\n\n[Master report directory]('+master_url+')\n\nPath symbols identify operator-configured locations. Exact run identifiers and deployment paths are retained in the [consolidated evidence]('+cfg['evidence_url']+').\n\n'+body+'\n'
            pages=render(content,destination,args.source.parent,args.renderer,args.font_dir,args.pdfinfo)
            results.append(dict(id=entry['id'],title=entry['title'],path='sections/'+name,pages=pages,bytes=destination.stat().st_size,sha256=hashlib.sha256(destination.read_bytes()).hexdigest()))
            print('Built '+name+' ('+str(pages)+' pages)',file=sys.stderr,flush=True)
        index_meta=re.sub(r'^title: .*$', 'title: "DeepClust project: master report directory"',meta,flags=re.M)
        content='---'+index_meta+'---\n\n'+intro+'\n\nThis directory links to smaller topic PDFs. They are built from one canonical source document; all project statistics remain in `data/project-evidence.json`. The GitHub repository is private, so opening linked files may require signing in.\n\n# Topic PDFs\n\n'
        for i,item in enumerate(results,1):
            url=cfg['base_url'].rstrip('/')+'/'+item['path']
            content+=str(i)+'. ['+item['title']+']('+url+') — '+str(item['pages'])+(' page.\n' if item['pages']==1 else ' pages.\n')
        content+='\nEach topic PDF links back to this directory. [Canonical Markdown source]('+cfg['source_url']+') and [consolidated evidence]('+cfg['evidence_url']+').\n'
        master=staging/'project_report.pdf';pages=render(content,master,args.source.parent,args.renderer,args.font_dir,args.pdfinfo)
        for entry in results:(staging/Path(entry['path']).name).replace(args.output_dir/entry['path'])
        master.replace(args.output_dir/'project_report.pdf')
    result=dict(status='complete',source_sha256=hashlib.sha256(text.encode()).hexdigest(),config_sha256=hashlib.sha256(args.config.read_bytes()).hexdigest(),master=dict(path='project_report.pdf',pages=pages,sha256=hashlib.sha256((args.output_dir/'project_report.pdf').read_bytes()).hexdigest()),sections=results)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ['source','config','output-dir','renderer','font-dir','pdfinfo']:p.add_argument('--'+flag,type=Path,required=True)
    build(p.parse_args())
