#!/usr/bin/env python3
"""Export public IMG genome metadata using the current Genome Search table controls."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import csv
import hashlib
import html
import json
from pathlib import Path
import re
import time
from urllib.parse import urlsplit,urljoin,urlencode,parse_qs

import yaml

from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb,Page
from scripts.deepclust.common.nucleotide_common import write_json,now
from scripts.deepclust.common.script_config import ArgumentParser,default_value


def clean(value):
    return html.unescape(re.sub('<[^>]*>','',str(value).split('#==#')[0])).strip()


def normalize(row):
    if len(row)!=14:raise ValueError('Unknown genome-table column layout')
    taxon=clean(row[6]);project=clean(row[9]);public=clean(row[11])
    if not taxon.isdigit() or public!='Yes':raise ValueError('Table lacks a public numeric IMG taxon')
    if project and not re.fullmatch(r'Ga\d+',project):raise ValueError('Unknown GOLD project identifier format')
    return dict(img_taxon_id=taxon,project_id=project,name=clean(row[4]),domain=clean(row[1]),
                dataset_type=clean(row[7]),is_public=public,submission_id=clean(row[10]),
                sequencing_project_id=clean(row[8]),genome_size=clean(row[12]),gene_count=clean(row[13]))


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--base-url',required=True)
    parser.add_argument('--cookie-file',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--domain',action='append',help='Restrict the export to named domain choices; otherwise all current choices')
    parser.add_argument('--refresh',action='store_true',help='Replace completed metadata partitions instead of reusing this snapshot')
    parser.add_argument('--mode',choices=['search','browser'],default=default_value(__file__,'mode'))
    for name in ['timeout_seconds','request_interval']:
        parser.add_argument('--'+name.replace('_','-'),type=float,default=default_value(__file__,name))
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    web=ImgWeb(args.base_url,args.cookie_file,(15,args.timeout_seconds),2,{},args.request_interval)
    web.observer=lambda event:print(json.dumps({k:v for k,v in event.items() if k in ['event','method','status','seconds','bytes','url']}),flush=True)
    text,_=web.request('get',args.base_url+'?section=GenomeSearch&page=searchForm')
    match=re.search(r'setJSObjects\(\s*(\{.*?\})\s*\);',text,re.S)
    if not match:raise ValueError('Search form metadata schema unavailable')
    obj=yaml.safe_load(match[1]);fields={v['param']:(a['name'],v) for a in obj['category'] for v in a['value']}
    choices=[x['label'] for x in fields['t.domain'][1]['children']]
    meta_links={}
    if args.mode=='browser':
        home,_=web.request('get',args.base_url)
        for link in Page(home).links:
            params=parse_qs(urlsplit(link['href']).query)
            if params.get('section')==['TaxonList'] and params.get('page')==['taxonListAlpha2'] and params.get('domain'):
                key=params['domain'][0]
                count=int(link['text'].replace(',','')) if link['text'].replace(',','').isdigit() else -1
                if key not in meta_links or count>meta_links[key][0]:meta_links[key]=(count,urljoin(args.base_url,link['href']))
        choices=[c for c in choices if c!='*Microbiome']+['metagenome:'+c for c in meta_links]
    domains=args.domain or choices
    if not set(domains)<=set(choices):raise ValueError('Requested domain not offered by current IMG search/browser')
    form=next(f for f in Page(text).forms if ('page','advancedSearch') in f['fields'])
    initial=[(n,v) for n,v in form['fields'] if n not in ['constructedMetadataQuery','constructedMetadataQueryDisplay']]
    all_rows={};receipts=[]
    for index,domain in enumerate(domains):
        stem=re.sub('[^A-Za-z0-9_-]','_',domain)
        receipt_path=args.output/(stem+'.receipt.json');raw_path=args.output/(stem+'.table.json')
        query=f'({fields["t.is_public"][0]} -- t.is_public [ Yes ]) AND ({fields["t.domain"][0]} -- t.domain [ {domain} ])'
        if args.mode=='browser':query='public_genome_browser:'+domain
        result=dict(domain=domain,query=query,started=now(),status='requesting')
        if not args.refresh and receipt_path.exists() and raw_path.exists():
            saved=json.loads(receipt_path.read_text());raw=raw_path.read_text()
            if saved.get('status')=='complete' and saved.get('query')==query and hashlib.sha256(raw.encode()).hexdigest()==saved.get('sha256'):
                rows=[normalize(row) for row in json.loads(raw)['data']]
                if args.mode=='browser':
                    for row,original in zip(rows,json.loads(raw)['data']):
                        row['submission_id']=clean(original[8]);row['sequencing_project_id']=clean(original[10])
                for row in rows:all_rows[row['img_taxon_id']]=row
                receipts.append(saved);print('REUSE',domain,len(rows),flush=True);continue
        write_json(receipt_path,result)
        print('PARTITION',domain,flush=True)
        try:
            if args.mode=='browser':
                url=meta_links[domain.split(':',1)[1]][1] if domain.startswith('metagenome:') else args.base_url+'?'+urlencode(dict(section='TaxonList',page='taxonListAlpha',domain=domain))
                page,_=web.request('get',url)
                browser_forms=[f for f in Page(page).forms if any(n=='genomeData' for n,v in f['fields'])]
                if len(browser_forms)==1:
                    selected=browser_forms[0]
                    extra=['t.submission_id','t.analysis_project_id','t.sequencing_gold_id','t.is_public']
                    if any(not any(c['name']=='genome_field_col' and c['value']==key for c in selected['choices']) for key in extra):
                        raise ValueError('Genome browser does not offer the required ID/public columns')
                    values=[(n,v) for n,v in selected['fields'] if n!='genome_field_col']
                    page,_=web.request('post',args.base_url,values+[('genome_field_col',key) for key in extra]+[('_section_GenomeList_genomeList','Redisplay')])
            else:
                page,_=web.request('post',args.base_url,initial+[('constructedMetadataQuery',query),('constructedMetadataQueryDisplay',query),('advancedMetadata','Search')])
            table_forms=[f for f in Page(page).forms if any(n=='genomeData' for n,v in f['fields']) and any(n=='url' for n,v in f['fields'])]
            zero=False
            if len(table_forms)!=1:
                # Public search errors are recorded without hidden/session fields.
                lines=re.sub(r'<(script|style)\b[^>]*>.*?</\1>',' ',page,flags=re.S|re.I)
                lines=html.unescape(re.sub('<[^>]*>',' ',lines))
                result['message']=re.sub(r'\s+',' ',lines)[-1800:]
                zero=bool(re.search(r'Final Combination:\s*0\s*count|\b0 genomes? (?:retrieved|found)',re.sub(r'\s+',' ',lines)))
                if not zero:raise ValueError('Public domain search did not return one genome table')
            if zero:
                inputs={};raw='{"data":[]}';payload=json.loads(raw)
            else:
                inputs=dict(table_forms[0]['fields']);url=inputs['url'];parsed=urlsplit(url)
                if parsed.scheme!='https' or parsed.hostname!=urlsplit(args.base_url).hostname:
                    raise ValueError('Unexpected table-data origin')
                raw,_=web.request('get',url);payload=json.loads(raw)
            if not isinstance(payload,dict) or not isinstance(payload.get('data'),list):raise ValueError('Unknown table JSON schema')
            rows=[normalize(row) for row in payload['data']]
            if args.mode=='browser':
                for row,original in zip(rows,payload['data']):
                    row['submission_id']=clean(original[8]);row['sequencing_project_id']=clean(original[10])
            if len({row['img_taxon_id'] for row in rows})!=len(rows):raise ValueError('Duplicate taxon in one domain export')
            expected_domain='*Microbiome' if domain.startswith('metagenome:') else domain
            plasmid_group=args.mode=='browser' and domain.startswith('Plasmid:')
            combined_group=args.mode=='browser' and domain=='metagenome:CombinedAssembly'
            if any(not (row['dataset_type'].startswith('Combined Assembly') if combined_group else row['domain'].startswith('Plasmid:') if plasmid_group else row['domain']==expected_domain) for row in rows):
                raise ValueError('Domain filter did not match exported rows')
            temporary=Path(str(raw_path)+'.partial');temporary.write_text(raw);temporary.replace(raw_path)
            result.update(status='complete',rows=len(rows),sha256=hashlib.sha256(raw.encode()).hexdigest(),
                          note=re.sub('<[^>]*>',' ',inputs.get('note','')),exported_domains=sorted({row['domain'] for row in rows}))
            for row in rows:all_rows[row['img_taxon_id']]=row
        except Exception as error:
            result.update(status='failed',error_type=type(error).__name__)
            if isinstance(error,ValueError):result['validation_error']=str(error)
        result['finished']=now();write_json(receipt_path,result);receipts.append(result)
        write_json(args.output/'status.json',dict(updated=now(),status='running',
                   domains_complete=sum(r['status']=='complete' for r in receipts),domains_total=len(domains),
                   genomes=len(all_rows),partitions=receipts))
    names=['img_taxon_id','project_id','name','domain','dataset_type','is_public','submission_id','sequencing_project_id','genome_size','gene_count']
    temporary=args.output/'current_img_genomes.tsv.partial'
    with temporary.open('w') as out:
        writer=csv.DictWriter(out,delimiter='\t',fieldnames=names);writer.writeheader();writer.writerows(all_rows[k] for k in sorted(all_rows,key=int))
    temporary.replace(args.output/'current_img_genomes.tsv')
    status='complete' if all(r['status']=='complete' for r in receipts) else 'incomplete'
    write_json(args.output/'status.json',dict(updated=now(),status=status,domains_requested=domains,
               domains_offered=choices,genomes=len(all_rows),partitions=receipts))
    if status!='complete':raise SystemExit(1)


if __name__=='__main__':main()
