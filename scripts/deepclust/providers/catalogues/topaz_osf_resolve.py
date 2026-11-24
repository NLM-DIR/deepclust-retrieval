"""Check requested TOPAZ IDs against original OSF annotations; retain shared evidence."""
if __package__ in (None,''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse,fcntl,gzip,hashlib,json,time,threading
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from urllib.parse import unquote
import requests
from scripts.deepclust.common.nucleotide_common import fasta_records


def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    part=path.with_suffix(path.suffix+'.partial');part.write_text(json.dumps(value,indent=2)+'\n');part.replace(path)


def validate_cache_scope(cfg):
    cache=Path(cfg['cache_root']).resolve()
    receipt=Path(cfg['scan_receipt']).resolve()
    if receipt == cache or cache in receipt.parents:
        raise ValueError('TOPAZ request scan receipt must be outside the shared cache')


def merge_mappings(path, rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with Path(str(path)+'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        mappings=json.loads(path.read_text()) if path.exists() else {}
        for row in rows:
            mappings.setdefault(row['protein_id'],{})[row['mag']+':'+row['annotation_file_id']]=row
        if rows:save(path,mappings)
        return mappings


def check_bytes(data,entry):
    attr=entry['attributes'];hashes=attr['extra']['hashes']
    if len(data)!=attr['size']:raise ValueError('OSF size mismatch')
    for algorithm in ['sha256','md5']:
        if hashes.get(algorithm) and getattr(hashlib,algorithm)(data).hexdigest()!=hashes[algorithm]:
            raise ValueError('OSF '+algorithm+' mismatch')


def get(entry,cfg,stop):
    name=entry['attributes']['name'];path=Path(cfg['annotations_cache'])/name
    path.parent.mkdir(parents=True,exist_ok=True)
    with Path(str(path)+'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return get_locked(entry,cfg,stop,path)


def get_locked(entry,cfg,stop,path):
    if path.exists():
        data=path.read_bytes();check_bytes(data,entry);return data,True
    for attempt,delay in enumerate([0]+cfg['retry_delays_seconds']):
        if stop.is_set():raise RuntimeError('OSF rate limit; stopped further requests')
        if delay:time.sleep(delay)
        try:
            with requests.get(entry['links']['download'],timeout=tuple(cfg['timeout'])) as r:
                if r.status_code==429:
                    stop.set();raise RuntimeError('OSF HTTP 429; Retry-After='+r.headers.get('Retry-After','unspecified'))
                r.raise_for_status();data=r.content
            check_bytes(data,entry)
            path.parent.mkdir(parents=True,exist_ok=True);part=path.with_suffix(path.suffix+'.partial');part.write_bytes(data);part.replace(path)
            return data,False
        except requests.RequestException:
            if attempt==len(cfg['retry_delays_seconds']):raise


def scan(mag,inventory,proteins,cfg,stop):
    files=[f for f in inventory['files'] if f['attributes']['name'].endswith('.nr.gff3.gz')]
    if len(files)!=1:raise ValueError('Need one unambiguous nr.gff3.gz for '+mag)
    entry=files[0];data,reused=get(entry,cfg,stop);matches=[]
    wanted={p.removeprefix('TOPAZ_'):p for p in proteins}
    for line in gzip.decompress(data).decode().splitlines():
        if not line or line.startswith('#'):continue
        fields=line.split('\t')
        if len(fields)!=9:raise ValueError('Malformed GFF')
        attrs=dict(x.split('=',1) for x in fields[8].split(';') if '=' in x)
        native=unquote(attrs.get('ID',''))
        if native not in wanted:continue
        protein=wanted[native];encoded=protein.removeprefix('TOPAZ_').rsplit('_gene',1)[0]
        if fields[0]!=encoded:raise ValueError('Original contig ID differs from protein ID')
        matches.append(dict(protein_id=protein,source_gene_id=native,contig_id=fields[0],mag=mag,
            gff_feature=fields[2],gene_start=int(fields[3]),gene_end=int(fields[4]),strand=fields[6],
            annotation_file_id=entry['id'],annotation_url=entry['links']['download'],
            annotation_sha256=hashlib.sha256(data).hexdigest(),nucleotide_length=None,status='annotation_verified'))
    return dict(mag=mag,annotation_file_id=entry['id'],annotation_sha256=hashlib.sha256(data).hexdigest(),
                matches=matches,reused=reused)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.config.read_text());validate_cache_scope(cfg)
    inventories=json.loads(Path(cfg['inventory']).read_text())
    with Path(cfg['protein_fasta']).open() as f:proteins={h.split()[0]:s for h,s in fasta_records(f)}
    mapping_path=Path(cfg['mapping_cache']);mapped=merge_mappings(mapping_path,[])
    receipt_path=Path(cfg['scan_receipt']);old=json.loads(receipt_path.read_text()) if receipt_path.exists() else {}
    wanted_key=hashlib.sha256('\n'.join(sorted(proteins)).encode()).hexdigest()
    receipts=old.get('checked',{}) if old.get('requested_sha256')==wanted_key else {}
    errors={};stop=threading.Event()
    with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
        jobs={pool.submit(scan,name,inv,proteins,cfg,stop):name for name,inv in inventories.items() if name not in receipts}
        for future in as_completed(jobs):
            name=jobs[future]
            try:
                result=future.result();receipts[name]=result
                for row in result['matches']:
                    print(json.dumps(row),flush=True)
                mapped=merge_mappings(mapping_path,result['matches'])
            except Exception as e:errors[name]=str(e);print(json.dumps(dict(mag=name,error=str(e))),flush=True)
            save(receipt_path,dict(requested_sha256=wanted_key,requested=list(proteins),checked=receipts,errors=errors,
                inventories_available=len(inventories),complete_available_inventories=len(receipts)==len(inventories)))
            if len(receipts)%10==0:print('Annotation files checked',len(receipts),'/',len(inventories),flush=True)
    mapped=merge_mappings(mapping_path,[])
    print(json.dumps(dict(proteins=len(proteins),mapped=sum(bool(mapped.get(p)) for p in proteins),
        missing=[p for p in proteins if not mapped.get(p)],errors=errors)),flush=True)

if __name__=='__main__':main()
