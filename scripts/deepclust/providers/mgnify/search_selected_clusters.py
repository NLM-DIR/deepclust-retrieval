#!/usr/bin/env python3
"""Extract MGnify90 hit clusters and re-search their members by query."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import subprocess
import sys

import duckdb

FIELDS = ['qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend',
          'sstart','send','evalue','bitscore','qlen','slen','qcovhsp','scovhsp']


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('representative-hits','membership','sequences','query','fasta',
                 'database','hits','status','diamond','scratch'):
        p.add_argument('--'+name,type=Path,required=True)
    for name in ('threads','dbsize','index-chunks','max-target-seqs','max-hsps'):
        p.add_argument('--'+name,type=int,required=True)
    p.add_argument('--evalue',type=float,required=True)
    p.add_argument('--block-size',type=float,required=True)
    p.add_argument('--memory-limit',required=True)
    p.add_argument('--sensitivity',required=True,choices=['sensitive','more-sensitive','very-sensitive','ultra-sensitive'])
    p.add_argument('--no-ranking',action='store_true')
    a=p.parse_args()
    if min(a.threads,a.dbsize,a.index_chunks,a.evalue,a.block_size)<=0 or min(a.max_target_seqs,a.max_hsps)<0:
        p.error('Invalid search settings')
    outputs=[a.fasta,a.database,a.hits,a.status]
    if len({p.resolve() for p in outputs})!=len(outputs) or any(p.exists() for p in outputs):
        raise FileExistsError('Outputs must be distinct and must not already exist')
    state={'status':'reading_representative_hits','evalue_cutoff_strict':a.evalue}
    def save():
        tmp=a.status.with_suffix(a.status.suffix+'.partial')
        tmp.write_text(json.dumps(state,indent=2)+'\n');tmp.replace(a.status)
    try:
        save(); rep_queries=defaultdict(set)
        with a.representative_hits.open() as f:
            for row in csv.reader(f,delimiter='\t'):
                if not row or row[0]=='qseqid':continue
                if len(row)!=len(FIELDS):raise ValueError('Unexpected representative hit column count')
                if float(row[10])>=a.evalue:continue
                match=re.fullmatch(r'(?:Mgnify_)?MGYP(\d+)',row[1])
                if not match:raise ValueError('Unexpected representative ID: '+row[1])
                rep_queries[int(match[1])].add(row[0])
        state['representative_clusters']=len(rep_queries);save()
        if not rep_queries:
            a.fasta.write_text('');a.hits.write_text('\t'.join(FIELDS)+'\n')
            state.update(status='complete',members=0,hit_rows=0);save();return
        con=duckdb.connect(':memory:')
        con.execute("SET temp_directory=''")
        con.execute('SET threads = '+str(a.threads))
        con.execute('SET memory_limit = ?', [a.memory_limit])
        state['status']='retrieving_cluster_members';save()
        member_queries=defaultdict(set);seen_reps=set()
        cursor=con.execute('SELECT cluster_rep,cluster_member FROM read_parquet(?) WHERE cluster_rep IN (SELECT UNNEST(?::BIGINT[]))',
                           [str(a.membership),list(rep_queries)])
        while rows:=cursor.fetchmany(10000):
            for rep,member in rows:
                if rep not in rep_queries:raise ValueError('Unrequested cluster returned')
                seen_reps.add(rep);member_queries[member].update(rep_queries[rep])
        missing=sorted(set(rep_queries)-seen_reps)
        if missing:raise ValueError('Membership not found for representatives: '+','.join(map(str,missing)))
        state.update(status='retrieving_protein_sequences',members=len(member_queries));save()
        found=set();partial=a.fasta.with_suffix(a.fasta.suffix+'.partial')
        cursor=con.execute('SELECT protein_id,sequence FROM read_parquet(?) WHERE protein_id IN (SELECT UNNEST(?::BIGINT[]))',
                           [str(a.sequences),list(member_queries)])
        with partial.open('w') as out:
            while rows:=cursor.fetchmany(10000):
                for protein,sequence in rows:
                    if protein not in member_queries or protein in found or not sequence:
                        raise ValueError('Unexpected, duplicate, or empty protein sequence: '+str(protein))
                    found.add(protein);out.write('>MGYP'+str(protein).zfill(12)+'\n'+sequence+'\n')
        missing=set(member_queries)-found
        if missing:raise ValueError('Protein sequences missing for '+str(len(missing))+' cluster members; first IDs: '+','.join(map(str,sorted(missing)[:20])))
        partial.replace(a.fasta);con.close();state['status']='building_selected_cluster_database';save()
        subprocess.run([str(a.diamond),'makedb','--in',str(a.fasta),'--db',str(a.database),
                        '--threads',str(a.threads),'--tmpdir',str(a.scratch)],check=True)
        state['status']='searching_selected_cluster_members';save()
        command=[str(a.diamond),'blastp','--query',str(a.query),'--db',str(a.database),
                 '--threads',str(a.threads),'--'+a.sensitivity,'--evalue',str(a.evalue),
                 '--dbsize',str(a.dbsize),'--max-target-seqs',str(a.max_target_seqs),
                 '--max-hsps',str(a.max_hsps),'--block-size',str(a.block_size),
                 '--index-chunks',str(a.index_chunks),'--tmpdir',str(a.scratch),
                 '--outfmt','6',*FIELDS]
        if a.no_ranking:command.append('--no-ranking')
        process=subprocess.Popen(command,stdout=subprocess.PIPE,text=True)
        rows_written=0;partial=a.hits.with_suffix(a.hits.suffix+'.partial')
        try:
            with partial.open('w',newline='') as out:
                writer=csv.writer(out,delimiter='\t',lineterminator='\n');writer.writerow(FIELDS)
                for row in csv.reader(process.stdout,delimiter='\t'):
                    if len(row)!=len(FIELDS):raise ValueError('Unexpected member hit column count')
                    match=re.fullmatch(r'MGYP(\d+)',row[1])
                    if not match or int(match[1]) not in member_queries:raise ValueError('Unexpected member ID: '+row[1])
                    if float(row[10])<a.evalue and row[0] in member_queries[int(match[1])]:
                        writer.writerow(row);rows_written+=1
        except BaseException:
            process.terminate();process.wait();raise
        if process.wait()!=0:raise RuntimeError('DIAMOND member search failed')
        partial.replace(a.hits);state.update(status='complete',hit_rows=rows_written,search_command=command);save()
    except Exception as error:
        state.update(status='failed',error=type(error).__name__+': '+str(error));save();raise


if __name__=='__main__':main()
