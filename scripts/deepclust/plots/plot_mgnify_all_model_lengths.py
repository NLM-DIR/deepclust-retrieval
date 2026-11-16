#!/usr/bin/env python3
"""Batch full-hit MGnify scaffold lengths across models, with shared contig reads."""
import argparse
from collections import Counter
import datetime
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import time

import numpy as np


def bit_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def bulk_lengths(con, members, nmodels, progress_seconds, status):
    """members maps protein ID to model bits. All SQLite request tables are RAM only."""
    model_mask = (1 << nmodels) - 1
    found_flag, valid_flag = 1 << nmodels, 1 << (nmodels + 1)
    indices = {}
    def models(mask):
        mask &= model_mask
        if mask not in indices:
            indices[mask] = tuple(bit_indices(mask))
        return indices[mask]
    selected, found, valid, links, invalid = ([0] * nmodels for _ in range(5))
    for mask in members.values():
        assert mask and not mask & ~model_mask
        for i in models(mask): selected[i] += 1
    con.execute('PRAGMA temp_store=MEMORY')
    con.execute('CREATE TEMP TABLE requested(protein_id INTEGER PRIMARY KEY)')
    with con:
        con.executemany('INSERT INTO requested VALUES (?)', ((pid,) for pid in sorted(members)))
    query = ('SELECT q.protein_id,l.contig_id FROM requested AS q '
             'CROSS JOIN links AS l ON l.protein_id=q.protein_id')
    status('querying_protein_links', requested_proteins=len(members),
           query=query, query_plan=[list(v) for v in con.execute('EXPLAIN QUERY PLAN '+query)])
    parents = {}
    last = start = time.monotonic()
    edge_count = 0
    for pid, cid in con.execute(query):
        mask = members[pid]
        idx = models(mask)
        if not mask & found_flag:
            for i in idx: found[i] += 1
            members[pid] = mask | found_flag
        for i in idx: links[i] += 1
        prior = parents.get(cid)
        if prior is None: parents[cid] = pid
        elif isinstance(prior, int): parents[cid] = [prior, pid]
        else: prior.append(pid)
        edge_count += 1
        if time.monotonic() - last >= progress_seconds:
            status('querying_protein_links', links_read=edge_count, distinct_contigs=len(parents),
                   elapsed_seconds=time.monotonic()-start)
            last = time.monotonic()
    con.execute('DROP TABLE requested')
    distinct = len(parents)
    status('loading_contig_requests', links_read=edge_count, distinct_contigs=distinct)
    con.execute('CREATE TEMP TABLE requested_contigs(contig_id INTEGER PRIMARY KEY)')
    with con:
        con.executemany('INSERT INTO requested_contigs VALUES (?)', ((cid,) for cid in sorted(parents)))
    query = ('SELECT q.contig_id,s.contig_length FROM requested_contigs AS q '
             'LEFT JOIN scaffolds AS s ON s.contig_id=q.contig_id')
    status('querying_contig_lengths', query=query,
           query_plan=[list(v) for v in con.execute('EXPLAIN QUERY PLAN '+query)])
    lengths = [Counter() for _ in range(nmodels)]
    last = start = time.monotonic()
    done = consumed = 0
    for cid, length in con.execute(query):
        pids = parents.pop(cid)
        if isinstance(pids, int): pids = (pids,)
        good = isinstance(length, int) and length > 0
        for pid in pids:
            mask = members[pid]
            idx = models(mask)
            if good:
                for i in idx: lengths[i][length] += 1
                if not mask & valid_flag:
                    for i in idx: valid[i] += 1
                    members[pid] = mask | valid_flag
            else:
                for i in idx: invalid[i] += 1
            consumed += 1
        done += 1
        if time.monotonic() - last >= progress_seconds:
            status('querying_contig_lengths', contigs_read=done, distinct_contigs=distinct,
                   links_accounted_for=consumed, elapsed_seconds=time.monotonic()-start)
            last = time.monotonic()
    assert not parents and done == distinct and consumed == edge_count
    con.execute('DROP TABLE requested_contigs')
    result = []
    for i in range(nmodels):
        assert valid[i] <= found[i] <= selected[i]
        assert sum(lengths[i].values()) + invalid[i] == links[i]
        result.append(dict(selected_proteins=selected[i], proteins_with_links=found[i],
                           proteins_with_valid_lengths=valid[i], proteins_without_links=selected[i]-found[i],
                           proteins_without_valid_lengths=selected[i]-valid[i], total_links=links[i],
                           invalid_length_links=invalid[i], plotted_links=sum(lengths[i].values()),
                           lengths=lengths[i]))
    return result, dict(distinct_contigs=distinct, distinct_protein_contig_links=edge_count)


def summarize(lengths, bins, percentiles):
    if not lengths:
        return dict(histogram_counts=[], histogram_edges_bp=[], stats=None)
    values = np.array(sorted(lengths), dtype=np.int64)
    weights = np.array([lengths[int(v)] for v in values], dtype=np.int64)
    cumulative = np.cumsum(weights)
    n = int(cumulative[-1])
    def percentile(q):
        rank = (n - 1) * q / 100
        lo, hi = int(np.floor(rank)), int(np.ceil(rank))
        a = int(values[np.searchsorted(cumulative, lo, side='right')])
        b = int(values[np.searchsorted(cumulative, hi, side='right')])
        return a + (b-a)*(rank-lo)
    low, high = int(values[0]), int(values[-1])
    upper = high if high > low else low+1
    edges = np.geomspace(low, upper, bins+1); edges[0], edges[-1] = low, upper
    counts, edges = np.histogram(values, bins=edges, weights=weights)
    assert int(counts.sum()) == n
    return dict(histogram_counts=counts.tolist(), histogram_edges_bp=edges.tolist(),
                stats=dict(minimum_bp=low, maximum_bp=high, mean_bp=float(np.average(values, weights=weights)),
                           percentiles_bp={str(q):percentile(q) for q in percentiles}))


def run(cfg):
    root = Path(cfg['output_directory']); root.mkdir(exist_ok=True)
    state = dict(config=cfg, started=datetime.datetime.now().astimezone().isoformat())
    def status(stage, **kw):
        state.update(stage=stage, updated=datetime.datetime.now().astimezone().isoformat(), **kw)
        path=root/'receipt.json'; temp=path.with_suffix('.new')
        temp.write_text(json.dumps(state,indent=2)+'\n');temp.replace(path)
        print(json.dumps(dict(stage=stage,**kw)),flush=True)
    try:
        names=[m['model'] for m in cfg['models']]
        assert len(names)==len(set(names)), 'Duplicate model names'
        assert all(re.fullmatch(r'[A-Za-z0-9_-]+',n) for n in names), 'Unsafe model name for output filename'
        bits={n.encode():1<<i for i,n in enumerate(names)}
        source=Path(cfg['hits']);st=source.stat()
        summary=json.loads(Path(cfg['summary']).read_text());assert summary['status']=='complete'
        digest=hashlib.sha256();members={};rows=Counter();status('selecting_hits')
        with source.open('rb') as f:
            header=next(f);digest.update(header);columns=header.rstrip(b'\n').split(b'\t')
            pi,mi=columns.index(b'target'),columns.index(b'model')
            for total,line in enumerate(f,1):
                digest.update(line);v=line.split(b'\t',max(pi,mi)+1)
                if v[pi].startswith(b'Mgnify_MGYP'):
                    pid=int(v[pi][11:]);mask=bits[v[mi]];members[pid]=members.get(pid,0)|mask;rows[v[mi]]+=1
                if total%cfg['progress_rows']==0:status('selecting_hits',rows_read=total,selected_unique=len(members))
        assert total==summary['outputs']['hits']['rows'] and digest.hexdigest()==summary['outputs']['hits']['sha256']
        assert (source.stat().st_size,source.stat().st_mtime_ns)==(st.st_size,st.st_mtime_ns)
        assert len(members)==cfg['expected_mgnify_unique']
        for m in cfg['models']:assert rows[m['model'].encode()]==m['expected_mgnify_rows']
        source_hash=digest.hexdigest();db=Path(cfg['sqlite']);dbstat=db.stat()
        reused={};reused_mask=0
        for rp in cfg['reuse_receipts']:
            d=json.loads(Path(rp).read_text());assert d['stage']=='complete' and d['hits_sha256']==source_hash
            assert d['sqlite_bytes']==dbstat.st_size and d['sqlite_mtime_ns']==dbstat.st_mtime_ns
            name=d['config']['model'];reused[name]=d;reused_mask|=bits[name.encode()]
        # Drop completed-model membership bits; a shared protein still gets its remaining-model lengths.
        keep=((1<<len(names))-1)^reused_mask
        members={pid:mask&keep for pid,mask in members.items() if mask&keep}
        status('loading_protein_requests',selected_remaining=len(members),reused_models=list(reused))
        con=sqlite3.connect(db.as_uri()+'?mode=ro&immutable=1',uri=True)
        con.execute('PRAGMA temp_store=MEMORY');con.execute('PRAGMA cache_size=-'+str(cfg['sqlite_cache_kib']))
        results,details=bulk_lengths(con,members,len(names),cfg['progress_seconds'],status);con.close();del members
        audit=json.loads(Path(cfg['link_audit_receipt']).read_text());assert audit['stage']=='complete'
        checked={v['model']:v for v in audit['models']}
        receipts=[]
        for i,name in enumerate(names):
            plotcfg=dict(cfg['plot']);plotcfg.update(model=name,title=cfg['title_template'].format(model=name),
                output_png=str(Path(cfg['figure_directory'])/cfg['figure_filename_template'].format(model=name)))
            if name in reused:
                d=dict(reused[name]);d['config']={**d['config'],**plotcfg};d['reused_source_receipt']=cfg['reuse_receipts'][list(reused).index(name)]
            else:
                d=results[i];lengths=d.pop('lengths');counts_file=root/(name+'.length_counts.tsv.gz')
                with gzip.open(counts_file,'wt',compresslevel=cfg['gzip_compresslevel']) as f:
                    f.write('length_bp\tprotein_scaffold_links\n')
                    for length,count in sorted(lengths.items()):f.write(f'{length}\t{count}\n')
                d.update(stage='complete',config={**plotcfg,'length_counts':str(counts_file)},
                         hits_sha256=source_hash,sqlite_bytes=dbstat.st_size,sqlite_mtime_ns=dbstat.st_mtime_ns,
                         **summarize(lengths,plotcfg['histogram_bins'],plotcfg['percentiles']))
            assert d['selected_proteins']==checked[name]['unique_proteins']
            assert d['proteins_with_links']==checked[name]['with_links'] and d['proteins_without_links']==checked[name]['missing_links']
            rp=root/(name+'.json');rp.write_text(json.dumps(d,indent=2)+'\n');receipts.append(str(rp))
        status('lengths_complete',model_receipts=receipts,batch=details,hits_sha256=source_hash,
               validation='All model linked/missing counts match independent all-model audit; all valid and invalid links reconciled; reused completed model distributions.')
        try:
            from .fit_mgnify_scaffold_length_tail import run as draw
        except ImportError:
            from fit_mgnify_scaffold_length_tail import run as draw
        Path(cfg['figure_directory']).mkdir(exist_ok=True)
        status('plotting')
        draw(dict(cfg['regression'], receipts=receipts))
        figures = ([cfg['regression']['combined_figure']['output_png']]
                   if 'combined_figure' in cfg['regression'] else
                   [json.loads(Path(p).read_text())['config']['output_png'] for p in receipts])
        status('complete', figures=figures)
    except BaseException as e:
        status('failed',error=repr(e));raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True)
    run(json.loads(p.parse_args().config.read_text()))
