#!/usr/bin/env python3
"""Retrieve complete original Tara scaffolds for MetaEuk protein accessions."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import fcntl
import gzip
import json
from pathlib import Path
import re
from types import SimpleNamespace

from scripts.deepclust.providers.img.img_project_cache import ProjectCache
from scripts.deepclust.common.nucleotide_common import Runner, fasta_records, now, write_json

BASE = source_setting(__file__, 'BASE')
NAME = source_setting(__file__, 'NAME')
MD5 = source_setting(__file__, 'MD5')
SIZE = source_setting(__file__, 'SIZE')
RELEASE = source_setting(__file__,'RELEASE')



def source_contig(protein):
    # A reference protein in the prefix may itself contain an ERR accession.
    # Only the target contig immediately before strand/score is the parent.
    matches = re.findall(r'([SED]RR\d+_k\d+_\d+)_[+-]\|',protein)
    if len(matches)!=1:
        raise ValueError('MetaEuk target scaffold identifier missing or ambiguous')
    return matches[0]


def export_original_hits(runner):
    extra=['metaeuk_status','metaeuk_contig_id','metaeuk_length','metaeuk_source_url']
    with (runner.directory/'hits.tsv').open() as inp,(runner.directory/'hits_with_nucleotides.tsv.partial').open('w') as out:
        reader=csv.DictReader(inp,delimiter='\t')
        if set(extra)&set(reader.fieldnames):raise ValueError('Output column collision')
        writer=csv.DictWriter(out,fieldnames=reader.fieldnames+extra,delimiter='\t',lineterminator='\n');writer.writeheader()
        for row in reader:
            status,records=runner.db.execute('SELECT status,records FROM tasks WHERE protein=?',(row['member_id'],)).fetchone()
            for record in json.loads(records) or [{}]:
                writer.writerow(dict(row,metaeuk_status=status,metaeuk_contig_id=record.get('nucleotide_id',''),
                    metaeuk_length=record.get('length',''),metaeuk_source_url=record.get('source_url','')))
    (runner.directory/'hits_with_nucleotides.tsv.partial').replace(runner.directory/'hits_with_nucleotides.tsv')


def run(args):
    cache=ProjectCache(args.cache);project=cache.project('MetaEuk_'+RELEASE,metadata=dict(release=RELEASE,source_url=BASE))
    write_json(args.root/'metaeuk/source_status.json',dict(updated=now(),stage='downloading_verified_original_scaffolds',source_url=BASE+NAME,bytes=SIZE))
    version,path,reused=cache.fetch(project,BASE+NAME,BASE+NAME,NAME,'nucleotide',SIZE,MD5)
    write_json(args.root/'metaeuk/source_status.json',dict(updated=now(),stage='extracting_original_scaffolds',source_version=version,reused=reused))
    runner=Runner(SimpleNamespace(root=args.root,mapping=None,http_cache=args.cache),'metaeuk');runner.seed()
    rows=runner.db.execute('SELECT protein FROM tasks ORDER BY priority').fetchall()
    wanted={};unparsed=[]
    for (protein,) in rows:
        try:wanted.setdefault(source_contig(protein),[]).append(protein)
        except ValueError:unparsed.append(protein)
    found={}
    with gzip.open(path,'rt') as handle:
        for header,sequence in fasta_records(handle):
            identifier=header.split()[0]
            if identifier in wanted:
                if identifier in found:raise ValueError('Duplicate original MetaEuk scaffold header')
                found[identifier]=(header,sequence)
    for contig,proteins in wanted.items():
        for protein in proteins:
            if contig in found:
                header,sequence=found[contig]
                record=runner.store(dict(nucleotide_id=contig,header=header,sequence=sequence,source_url=BASE+NAME,
                    source_version=version,source_md5=MD5,sequence_kind='full_original_source_scaffold',
                    evidence='MetaEuk_'+RELEASE+'_exact_published_original_target_scaffold'))
                runner.db.execute('UPDATE tasks SET status=?,detail=?,records=? WHERE protein=?',('downloaded','',json.dumps([record]),protein))
            else:runner.db.execute('UPDATE tasks SET status=?,detail=? WHERE protein=?',('original_scaffold_not_in_published_release',contig,protein))
    for protein in unparsed:
        runner.db.execute('UPDATE tasks SET status=?,detail=? WHERE protein=?',('target_contig_id_not_parsed',protein,protein))
    runner.db.commit();runner.export();export_original_hits(runner);result=runner.snapshot(running=False)
    write_json(args.root/'metaeuk/source_status.json',dict(updated=now(),stage='source_pass_finished',result=result,source_version=version))
    runner.db.close();cache.db.close()


def main():
    parser=ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--cache',type=Path,required=True)
    args=parser.parse_args();args.cache.mkdir(parents=True,exist_ok=True)
    with (args.root/'metaeuk/worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);run(args)


if __name__=='__main__':main()
