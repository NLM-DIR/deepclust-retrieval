#!/usr/bin/env python3
"""Merge complete public IMG metadata exports, preserving all taxon IDs and validating project identity."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import csv
import json
from pathlib import Path
import sys

from scripts.deepclust.common.script_config import ArgumentParser
from scripts.deepclust.common.nucleotide_common import now,write_json


def main():
    parser=ArgumentParser(source_id=__file__,description=__doc__)
    parser.add_argument('--input',action='append',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();merged={};sources=[];names=None
    for root in args.input:
        state=json.loads((root/'status.json').read_text())
        if state['status']!='complete':raise ValueError('All source catalogue partitions must be complete')
        with (root/'current_img_genomes.tsv').open() as handle:
            reader=csv.DictReader(handle,delimiter='\t');names=reader.fieldnames;count=0;added=0
            for row in reader:
                if row['is_public']!='Yes' or not row['img_taxon_id'].isdigit():raise ValueError('Invalid public taxon row')
                key=row['img_taxon_id'];old=merged.get(key)
                if old and old['project_id'] and row['project_id'] and old['project_id']!=row['project_id']:
                    raise ValueError('Conflicting GOLD projects for the same taxon')
                if old and old['domain']!=row['domain']:raise ValueError('Conflicting domains for the same taxon')
                if old and not row['project_id']:row['project_id']=old['project_id']
                added+=not bool(old);merged[key]=row;count+=1
        if count!=state['genomes']:raise ValueError('Source row count differs from complete receipt')
        sources.append(dict(root=str(root),rows=count,added_taxa=added,domains=state.get('domains_requested')))
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'current_img_genomes.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=names,delimiter='\t');writer.writeheader()
        writer.writerows(merged[k] for k in sorted(merged,key=int))
    result=dict(status='complete',updated=now(),genomes=len(merged),sources=sources,
                scope='Union of public IMG Genome Search and normal Genome Browser exports; all offered taxonomy domains and homepage metagenome categories included',
                validation='Public flags, unique numeric taxon IDs, complete source partition receipts, and matching project IDs on overlaps')
    write_json(args.output/'status.json',result);print(json.dumps(result),flush=True)


if __name__=='__main__':main()
