#!/usr/bin/env python3
"""Run a DIAMOND representative search and publish a completion receipt."""
import argparse
import json
from pathlib import Path
import subprocess

FIELDS=['qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend',
        'sstart','send','evalue','bitscore','qlen','slen','qcovhsp','scovhsp']


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('diamond','query','database','hits','status','scratch'):
        p.add_argument('--'+key,type=Path,required=True)
    for key in ('threads','dbsize','max-target-seqs','max-hsps','index-chunks'):
        p.add_argument('--'+key,type=int,required=True)
    p.add_argument('--evalue',type=float,required=True);p.add_argument('--block-size',type=float,required=True)
    p.add_argument('--sensitivity',choices=['sensitive','more-sensitive','very-sensitive','ultra-sensitive'],required=True)
    p.add_argument('--no-ranking',action='store_true');a=p.parse_args()
    if a.hits.exists() or a.status.exists():raise FileExistsError('Search output or status already exists')
    partial=a.hits.with_suffix(a.hits.suffix+'.partial')
    if partial.exists():raise FileExistsError('Partial search output already exists')
    command=[str(a.diamond),'blastp','--query',str(a.query),'--db',str(a.database),
             '--threads',str(a.threads),'--'+a.sensitivity,'--evalue',str(a.evalue),
             '--dbsize',str(a.dbsize),'--max-target-seqs',str(a.max_target_seqs),
             '--max-hsps',str(a.max_hsps),'--block-size',str(a.block_size),
             '--index-chunks',str(a.index_chunks),'--tmpdir',str(a.scratch),
             '--out',str(partial),'--outfmt','6',*FIELDS]
    if a.no_ranking:command.append('--no-ranking')
    def save(data):
        tmp=a.status.with_suffix(a.status.suffix+'.partial')
        tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(a.status)
    try:
        subprocess.run(command,check=True);partial.replace(a.hits)
        data=dict(status='complete',hits=str(a.hits),output_columns=FIELDS,command=command)
    except Exception as error:
        data=dict(status='failed',error=type(error).__name__+': '+str(error),command=command)
        save(data);raise
    save(data)


if __name__=='__main__':main()
