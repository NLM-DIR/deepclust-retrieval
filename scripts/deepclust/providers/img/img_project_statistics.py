#!/usr/bin/env python3
"""Read and validate project-wide IMG scaffold counts and native length bins."""
if __package__ in (None,''):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
import argparse
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from bs4 import BeautifulSoup
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb,Page
from scripts.deepclust.providers.img.img_request_retry import configure


def parse_statistics(genome_html,histogram_html,taxon):
    page=Page(genome_html)
    ids={r['cells'][1] for r in page.rows if len(r['cells'])==2 and r['cells'][0]=='Taxon Object ID'}
    if ids!={str(taxon)}:raise ValueError('Genome statistics identify a different or missing taxon')
    tab=BeautifulSoup(genome_html,'html.parser').find(id='genomedetail2')
    if tab is None:raise ValueError('Genome statistics tab missing')
    text=tab.get_text(' ',strip=True);result={}
    for label,key in [('Number of sequences','scaffolds'),('Number of bases','bases')]:
        match=re.search(label+r' ([\d,]+)',text)
        if not match:raise ValueError('Missing '+label)
        result[key]=int(match[1].replace(',',''))
    text=BeautifulSoup(histogram_html,'html.parser').get_text(' ',strip=True)
    result['bins']=[dict(low=int(a),high=int(b),count=int(c)) for a,b,c in re.findall(
        r'Scaffold length between\s+(\d+)\s*\.\.\s*(\d+)\s*\(\s*(\d+)\s*\)',text)]
    bins=result['bins']
    if not bins or sum(b['count'] for b in bins)!=result['scaffolds']:
        raise ValueError('Native bins do not reconcile to all assembled scaffolds')
    for i,b in enumerate(bins):
        if b['low']<=0 or b['high']<b['low'] or (i and bins[i-1]['high']+1!=b['low']):
            raise ValueError('Invalid/noncontiguous native length intervals')
    result.update(mean_length=result['bases']/result['scaffolds'],counts_reconcile=True,
                  binned_count=sum(b['count'] for b in bins))
    return result


def run(cfg):
    root=Path(cfg['output_directory']);root.mkdir(parents=True,exist_ok=True)
    mapping=cfg['mapping'];settings=json.loads(Path(mapping['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
    web=configure(ImgWeb(mapping['base_url'],Path(mapping['cookie_file']),tuple(mapping['timeout']),
                        mapping['max_hops'],settings,mapping['request_interval']),mapping)
    projects=[]
    try:
        for item in cfg['projects']:
            taxon=item['taxon'];bodies={};urls={};hashes={}
            if not str(taxon).isdigit():raise ValueError('Invalid taxon')
            for role,template in cfg['queries'].items():
                url=web.base_url+'?'+urlencode({k:v.format(taxon=taxon) for k,v in template.items()})
                path=root/(taxon+'.'+role+'.html')
                if path.exists() and cfg['reuse_html']:body=path.read_text()
                else:
                    body,_=web.request('get',url)
                    if not any(re.search(settings['taxon_discovery']['authenticated_link_pattern'],l['href'],re.I) for l in Page(body).links):
                        raise ValueError('IMG browser authentication required: '+web.base_url)
                    path.write_text(body)
                bodies[role]=body;urls[role]=url;hashes[role]=hashlib.sha256(body.encode()).hexdigest()
            result=dict(item,**parse_statistics(bodies['genome'],bodies['length_distribution'],taxon),
                        stats_url=urls['genome'],length_distribution_url=urls['length_distribution'],html_sha256=hashes)
            projects.append(result)
    finally:web.session.close()
    output=dict(projects=projects,source='IMG TaxonDetail and MetaDetail seqLengthScaffoldDist',
                scope='All assembled scaffolds; native provider bins, no within-bin interpolation')
    Path(cfg['output_statistics']).write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True)
    run(json.loads(p.parse_args().config.read_text()))
