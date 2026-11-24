#!/usr/bin/env python3
"""Retrieve original Tara scaffolds through the published OM-RGC v1 crosswalk."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import time
from types import SimpleNamespace
import urllib.parse

from scripts.deepclust.providers.agnostos.agnostos_source_contigs import TARA, fetch, source_records
from scripts.deepclust.providers.metaclust.metaclust_genbank import export_hits
from scripts.deepclust.providers.metaclust.metaclust_omrgc_metadata import MD5 as CATALOGUE_MD5
from scripts.deepclust.common.nucleotide_common import Client, Runner, now, write_json




def parse_gene(gene):
    match = re.fullmatch(r'(TARA_[^\s]+?)_(scaffold\d+_\d+)_gene\d+',gene)
    if match:
        return dict(sample_id=match[1],contig_id=match[1]+'_'+match[2])
    return None


def report(root, **values):
    row = dict(updated=now(),**values)
    write_json(root/'omrgc_contigs_status.json',row)
    print(json.dumps(row),flush=True)


def run(args):
    index = args.cache/'omrgc_v1.sqlite'
    deadline = time.monotonic()+args.max_wait_hours*3600
    while not index.exists():
        report(args.root/'metaclust',stage='waiting_for_verified_omrgc_index')
        if time.monotonic()>deadline:
            raise TimeoutError('OM-RGC metadata index wait limit exceeded')
        time.sleep(60)
    database = sqlite3.connect(index.as_uri()+'?mode=ro',uri=True)
    receipt = json.loads(database.execute('SELECT payload FROM receipt').fetchone()[0])
    if receipt.get('md5')!=CATALOGUE_MD5:
        raise ValueError('OM-RGC identifier index has unexpected source identity')
    task_db = sqlite3.connect((args.root/'metaclust/state.sqlite').as_uri()+'?mode=ro',uri=True)
    proteins = task_db.execute("SELECT protein FROM tasks WHERE protein LIKE 'metaclust_all_OM-RGC.%' AND status!='downloaded' ORDER BY priority").fetchall()
    task_db.close()
    mappings = []
    groups = {}
    for (protein,) in proteins:
        accession = protein.removeprefix('metaclust_all_')
        row = database.execute('SELECT source_gene_id FROM genes WHERE catalogue_id=?',(accession,)).fetchone()
        item = dict(protein_id=protein,omrgc_id=accession,source_gene_id=row[0] if row else '',
                    status='not_in_verified_omrgc_v1' if row is None else 'needs_verified_original_source_mapping')
        parsed = parse_gene(item['source_gene_id'])
        if parsed:
            item.update(parsed,status='mapped_to_original_tara_scaffold')
            groups.setdefault(parsed['sample_id'],[]).append(item)
        mappings.append(item)
    database.close()
    write_json(args.root/'metaclust/omrgc_hit_mapping.json',dict(updated=now(),input_root=str(args.root),mappings=mappings))
    with (args.root/'metaclust/omrgc_source_mapping.tsv').open('w') as out:
        fields=['protein_id','omrgc_id','source_gene_id','sample_id','contig_id','status']
        writer=csv.DictWriter(out,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(mappings)
    client = Client(args.cache)
    checks = client.text(TARA+'TARA243.AssemblyGenePrediction.md5')
    checksums = {line.split()[-1].rsplit('/',1)[-1]:line.split()[0] for line in checks.splitlines() if len(line.split())>=2}
    plans = []
    for sample,rows in sorted(groups.items(),key=lambda item:-len(item[1])):
        asset = {}
        try:
            name = sample+'.assembly.tsv.gz'
            checksum = checksums.get(name.removesuffix('.gz'))
            if not checksum:
                raise ValueError('Original Tara assembly absent from published checksum list')
            asset = dict(url=TARA+urllib.parse.quote(name,safe=''),format='tara_tsv.gz',uncompressed_md5=checksum)
            report(args.root/'metaclust',stage='retrieving_original_tara_assembly',sample=sample,proteins=len(rows),source_url=asset['url'])
            key=hashlib.sha256(asset['url'].encode()).hexdigest()
            source_cache = args.tara_cache if (args.tara_cache/'assets'/key).exists() else args.cache
            path = fetch(source_cache,asset['url'])
            wanted = {r['contig_id'] for r in rows}
            found = {}
            # Exhaust the generator: its final uncompressed MD5 check must pass
            # before a single scaffold is accepted into result state.
            for header,sequence,_ in source_records(path,asset):
                if header in wanted:
                    if header in found and found[header]!=sequence:
                        raise ValueError('Conflicting original Tara scaffold records')
                    found[header]=sequence
            with (args.root/'metaclust/worker.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                runner = Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache),'metaclust')
                for row in rows:
                    old = runner.db.execute('SELECT status FROM tasks WHERE protein=?',(row['protein_id'],)).fetchone()
                    if old and old[0]=='downloaded':
                        continue
                    if row['contig_id'] in found:
                        identifier='OM-RGC-v1|'+row['contig_id']
                        record = runner.store(dict(nucleotide_id=identifier,header=identifier,
                            sequence=found[row['contig_id']],source_url=asset['url'],
                            evidence='OMRGC_v1_published_GeneID_exact_original_Tara_scaffold',
                            sequence_kind='full_original_source_scaffold',original_gene_id=row['source_gene_id'],
                            omrgc_id=row['omrgc_id'],source_uncompressed_md5=checksum,
                            original_contig_id=row['contig_id']))
                        runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                            ('downloaded','',json.dumps([record]),row['protein_id']))
                    else:
                        runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',
                            ('original_scaffold_not_found',row['contig_id'],'[]',row['protein_id']))
                runner.db.commit()
                runner.snapshot()
                runner.db.close()
            plans.append(dict(sample=sample,proteins=len(rows),found=sum(r['contig_id'] in found for r in rows),state='processed',**asset))
        except Exception as error:
            plans.append(dict(sample=sample,proteins=len(rows),state='unresolved_original_source',error=repr(error),**asset))
            report(args.root/'metaclust',stage='source_unresolved',sample=sample,error=repr(error))
        write_json(args.root/'metaclust/omrgc_source_download_plan.json',dict(updated=now(),groups=plans,total_groups=len(groups)))
    with (args.root/'metaclust/worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        runner = Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache),'metaclust')
        runner.export()
        export_hits(runner)
        result = runner.snapshot(running=False)
        runner.db.close()
    report(args.root/'metaclust',stage='original_source_pass_finished',mapped_proteins=sum(len(r) for r in groups.values()),
           groups=len(groups),counts=result['counts'])


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--tara-cache',type=Path,required=True)
    parser.add_argument('--max-wait-hours',type=float,default=default_value(__file__, 'max_wait_hours'))
    args=parser.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    with (args.cache/'omrgc_contigs.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(args)


if __name__=='__main__':main()
