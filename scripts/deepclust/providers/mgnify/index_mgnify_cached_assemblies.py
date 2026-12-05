#!/usr/bin/env python3
"""Inventory all reusable MGnify assembly FASTA indexes from cached receipts."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re

from scripts.deepclust.common.nucleotide_common import now,write_json
from scripts.deepclust.common.script_config import ArgumentParser


PATTERN=re.compile(r'^https://www\.ebi\.ac\.uk/metagenomics/api/v1/analyses/(MGYA\d+)/file/(ERZ\d+)_FASTA\.fasta\.gz(?:\?.*)?$')


def build(cache,metadata_caches,workers,output):
    if workers<1:raise ValueError('Workers must be positive')
    directory=cache/'cache'
    def inspect(path):
        try:receipt=json.loads(path.read_text())
        except (ValueError,UnicodeError):return None
        url=receipt.get('url','');match=PATTERN.fullmatch(url)
        if not match or hashlib.sha256(url.encode()).hexdigest()!=path.stem:return None
        analysis,assembly=match.groups()
        candidates=[path.with_suffix('.fna.bgzf'),path.with_suffix('.fna')]
        fasta=next((f for f in candidates if f.is_file() and Path(str(f)+'.index.sqlite').is_file()),None)
        if fasta is None:return None
        version=None
        first=f'https://www.ebi.ac.uk/metagenomics/api/v1/assemblies/{assembly}/analyses?format=json'
        for root in metadata_caches:
            url_page=first;seen=set()
            while url_page and url_page not in seen:
                seen.add(url_page);body=root/hashlib.sha256(url_page.encode()).hexdigest()
                if not body.is_file():break
                try:metadata=json.loads(body.read_text())
                except (ValueError,UnicodeError):break
                for item in metadata.get('data',[]):
                    if item['id']==analysis:version=item['attributes'].get('pipeline-version')
                url_page=metadata.get('links',{}).get('next')
            if version is not None:break
        return assembly,dict(analysis=analysis,pipeline=version,fasta=str(fasta.resolve()),source_url=url,transfer_receipt=str(path.resolve()),fasta_bytes=fasta.stat().st_size)
    assemblies={}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for item in pool.map(inspect,directory.glob('*.json')):
            if item:
                assembly,entry=item;assemblies.setdefault(assembly,[]).append(entry)
    results=[dict(assembly=assembly,indexed_files=sorted(entries,key=lambda r:r['analysis'])) for assembly,entries in sorted(assemblies.items())]
    summary=dict(completed=now(),cache=str(cache.resolve()),assemblies=len(results),indexes=sum(len(r['indexed_files']) for r in results),results=results,scope='Completed cached receipt plus existing full processed FASTA and byte-offset index; source-file contents not rehashed by this inventory')
    output.parent.mkdir(parents=True,exist_ok=True);write_json(output,summary);print(json.dumps({k:v for k,v in summary.items() if k!='results'}));return summary


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--metadata-cache',type=Path,action='append',required=True)
    parser.add_argument('--workers',type=int,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();build(args.cache,args.metadata_cache,args.workers,args.output)


if __name__=='__main__':main()
