#!/usr/bin/env python3
"""Wait for LOGAN revalidation, retry failed runs, rebuild and publish the tree."""
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from Bio import SeqIO


def write_fasta(records, path):
    with Path(path).open('x') as handle:
        SeqIO.write(records, handle, 'fasta')


def run(cfg):
    controller = Path(cfg['revalidation_config'])
    while controller.exists():
        try:
            os.kill(cfg['revalidation_pid'], 0)
        except ProcessLookupError:
            raise RuntimeError('Revalidation stopped before its final merge')
        time.sleep(cfg['poll_seconds'])

    initial = cfg['revalidation_settings']
    final_table = Path(initial['output_table'])
    final_proteins = Path(initial['output_proteins'])
    final_contigs = Path(initial['output_contigs'])
    for path in (final_table, final_proteins, final_contigs):
        if not path.is_file():
            raise FileNotFoundError('Missing revalidation output: ' + str(path))
    with final_table.open() as handle:
        reader=csv.DictReader(handle,delimiter='\t');fields=reader.fieldnames;rows=list(reader)
    failed={r['protein_id'] for r in rows if r['status'] in ('error','worker_failed')}
    print('Initial transfer or worker failures:',len(failed),flush=True)
    temp_paths=[]
    try:
        if failed:
            prefix=Path(cfg['retry_prefix'])
            query=Path(str(prefix)+'.faa')
            retry_config=Path(str(prefix)+'.json')
            retry_table=Path(str(prefix)+'.tsv')
            retry_aa=Path(str(prefix)+'.proteins.faa')
            retry_nt=Path(str(prefix)+'.contigs.fna')
            temp_paths.extend([query,retry_config,retry_table,retry_aa,retry_nt])
            records=[r for r in SeqIO.parse(initial['proteins_fasta'],'fasta') if r.id in failed]
            if {r.id for r in records} != failed:
                raise ValueError('Retry IDs do not match original FASTA')
            write_fasta(records, query)
            runs={r.id.split('_')[0] for r in records}
            retry=dict(initial,proteins_fasta=str(query),tasks=min(len(runs),cfg['retry_tasks']),
                temporary_prefix=str(prefix)+'.task',output_table=str(retry_table),
                output_proteins=str(retry_aa),output_contigs=str(retry_nt))
            with retry_config.open('x') as h:json.dump(retry,h,indent=2);h.write('\n')
            def work(task):
                return subprocess.run([cfg['python'],'-B',cfg['revalidation_script'],
                    '--config',str(retry_config),'--task',str(task)],check=False).returncode
            with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:
                codes=list(pool.map(work,range(1,retry['tasks']+1)))
            print('Retry task exit codes:',codes,flush=True)
            subprocess.run([cfg['python'],'-B',cfg['revalidation_script'],
                            '--config',str(retry_config),'--merge'],check=True)
            with retry_table.open() as h:
                reader=csv.DictReader(h,delimiter='\t')
                if reader.fieldnames != fields:raise ValueError('Retry table schema differs')
                retried=list(reader)
            if {r['protein_id'] for r in retried} != failed:
                raise ValueError('Retry results do not cover failed inputs')
            # Replace only failed rows with results from the same search settings.
            replacements={}
            for row in retried:replacements.setdefault(row['protein_id'],[]).append(row)
            combined=[]; emitted=set()
            for row in rows:
                key=row['protein_id']
                if key in failed:
                    if key not in emitted:combined.extend(replacements[key]);emitted.add(key)
                else:combined.append(row)
            table_new=Path(str(prefix)+'.merged.tsv');aa_new=Path(str(prefix)+'.merged.faa');nt_new=Path(str(prefix)+'.merged.fna')
            temp_paths.extend([table_new,aa_new,nt_new])
            with table_new.open('x') as h:
                writer=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n')
                writer.writeheader();writer.writerows(combined)
            for target,extra,out in ((final_proteins,retry_aa,aa_new),(final_contigs,retry_nt,nt_new)):
                with out.open('x') as h:
                    for source in (target,extra):
                        with source.open() as inp:
                            for line in inp:h.write(line)
            os.replace(table_new,final_table);os.replace(aa_new,final_proteins);os.replace(nt_new,final_contigs)
            print('Retried proteins:',len(failed),'remaining errors:',
                  sum(r['status'] in ('error','worker_failed') for r in retried),flush=True)

        subprocess.run([cfg['python'],'-B',cfg['tree_coordinator'],cfg['tree_config']],check=True)
        repository=Path(cfg['repository'])
        git=cfg['git']
        subprocess.run([git,'diff','--check'],cwd=repository,check=True)
        subprocess.run([git,'add','--',*cfg['git_paths']],cwd=repository,check=True)
        subprocess.run([git,'-c','user.email='+cfg['git_email'],'commit','-m',cfg['commit_message']],cwd=repository,check=True)
        subprocess.run([git,'push'],cwd=repository,check=True)
        print('Tree, plot, replacement report and scripts pushed',flush=True)
    finally:
        prefix=Path(cfg['retry_prefix'])
        for path in prefix.parent.glob(prefix.name+'.task.*'):
            if path.is_file() and path.name.endswith(('.tsv','.faa','.fna','.done')):
                path.unlink()
        for p in temp_paths:
            if p.is_file():p.unlink()


if __name__ == '__main__':
    if len(sys.argv)!=2:raise SystemExit('usage: finish_logan_revalidation.py CONFIG.json')
    run(json.loads(Path(sys.argv[1]).read_text()))
