#!/usr/bin/env python3
"""Cache public GOLD bulk exports and build an indexed IMG project metadata lookup."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from scripts.deepclust.common.script_config import ArgumentParser, default_value, source_setting
import argparse
import csv
import datetime
import hashlib
import json
from pathlib import Path
import sqlite3
import time

import openpyxl
import requests

from scripts.deepclust.providers.img.img_project_cache import digest_file


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--rebuild',action='store_true')
    parser.add_argument('--refresh',action='store_true',help='Download current public exports and rebuild the catalogue')
    args=parser.parse_args()
    directory=args.root/'catalogue'
    directory.mkdir(parents=True,exist_ok=True)
    records=[]
    for mode,name in [('site_excel','goldData.xlsx'),('sra_biome_img_excel','sraBiomeImg.xlsx')]:
        url='https://gold.jgi.doe.gov/download?mode='+mode
        path=directory/name
        if args.refresh or not path.exists():
            response=requests.get(url,stream=True,timeout=(15,120));response.raise_for_status()
            partial=Path(str(path)+'.partial')
            with partial.open('wb') as out:
                for block in response.iter_content(2**20):
                    if block:out.write(block)
            expected=response.headers.get('Content-Length')
            if expected and partial.stat().st_size!=int(expected):raise ValueError('Incomplete bulk metadata export')
            if partial.open('rb').read(4)!=b'PK\x03\x04':raise ValueError('Export is not an XLSX file: '+name)
            # Keep the previous source until the replacement is a readable workbook.
            with partial.open('rb') as stream:
                probe=openpyxl.load_workbook(stream,read_only=True,data_only=True)
                probe.close()
            partial.replace(path)
        if path.open('rb').read(4)!=b'PK\x03\x04':raise ValueError('Export is not an XLSX file: '+name)
        records.append(dict(file=name,url=url,bytes=path.stat().st_size,sha256=digest_file(path)))
    (directory/'downloads.json').write_text(json.dumps(records,indent=2)+'\n')
    database=directory/'metadata.sqlite'
    if database.exists() and not (args.rebuild or args.refresh):
        print('REUSE',database,flush=True)
        return
    partial=Path(str(database)+'.partial')
    if partial.exists():partial.unlink()
    con=sqlite3.connect(partial)
    con.execute('PRAGMA journal_mode=OFF')
    con.execute('PRAGMA synchronous=OFF')
    con.executescript('''
        CREATE TABLE analysis_projects(gold_id TEXT PRIMARY KEY,name TEXT,type TEXT,img_taxon_ids TEXT,genbank TEXT,metadata TEXT);
        CREATE TABLE sequencing_projects(gold_id TEXT PRIMARY KEY,name TEXT,metadata TEXT);
        CREATE TABLE sra_img_projects(gold_id TEXT,metadata TEXT);
        CREATE TABLE img_taxa(img_taxon_id TEXT,gold_id TEXT,PRIMARY KEY(img_taxon_id,gold_id));
    ''')
    counts={}
    for filename,sheets in [('goldData.xlsx',['Analysis Project','Sequencing Project']),
                            ('sraBiomeImg.xlsx',['SRA biomes with IMG annotations'])]:
        book=openpyxl.load_workbook(directory/filename,read_only=True,data_only=True)
        for title in sheets:
            sheet=book[title]
            # GOLD's exports declare A1:A1 even though sheets contain many columns/rows.
            sheet.reset_dimensions()
            iterator=sheet.iter_rows(values_only=True)
            header=list(next(iterator));number=0;last=time.monotonic()
            for values in iterator:
                if not values or not values[0]:continue
                row=dict(zip(header,values));encoded=json.dumps(row,default=str)
                if title=='Analysis Project':
                    identifier=str(row['AP GOLD ID']);taxa=str(row.get('AP IMG TAXON ID') or '')
                    con.execute('INSERT INTO analysis_projects VALUES (?,?,?,?,?,?)',
                                (identifier,row.get('AP NAME'),row.get('AP TYPE'),taxa,row.get('AP GENBANK'),encoded))
                    import re
                    for taxon in re.findall(r'\d+',taxa):
                        con.execute('INSERT OR IGNORE INTO img_taxa VALUES (?,?)',(taxon,identifier))
                elif title=='Sequencing Project':
                    con.execute('INSERT INTO sequencing_projects VALUES (?,?,?)',
                                (row['PROJECT GOLD ID'],row.get('PROJECT NAME'),encoded))
                else:
                    con.execute('INSERT INTO sra_img_projects VALUES (?,?)',(row['AP GOLD ID'],encoded))
                number+=1
                if number%10000==0:con.commit()
                if time.monotonic()-last>=30:
                    print(datetime.datetime.now().astimezone().isoformat(),title,number,flush=True);last=time.monotonic()
            counts[title]=number;con.commit();print('IMPORTED',title,number,flush=True)
        book.close()
    con.execute('CREATE INDEX analysis_img ON analysis_projects(img_taxon_ids)')
    con.execute('CREATE INDEX sra_img_gold ON sra_img_projects(gold_id)')
    counts['distinct_img_taxa']=con.execute('SELECT COUNT(DISTINCT img_taxon_id) FROM img_taxa').fetchone()[0]
    counts['analysis_projects_with_img']=con.execute('SELECT COUNT(DISTINCT gold_id) FROM img_taxa').fetchone()[0]
    con.commit();con.close();partial.replace(database)
    result=dict(status='complete',created=datetime.datetime.now().astimezone().isoformat(),counts=counts,
                database=str(database),database_sha256=digest_file(database),downloads=records,
                coverage='Public GOLD exports, including IMG-linked projects; private projects are not included')
    (directory/'catalogue.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
