"""Durable reports for explicit per-scaffold missing-FASTA provider responses."""

import csv
import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import tempfile

FIELDS=('taxon','scaffold','length','reason','provider_message','source','checked_at')


def load_report(path):
    path=Path(path)
    if not path.exists():return []
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def publish_report(path,records):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with Path(str(path)+'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        rows={(r['taxon'],r['scaffold']):r for r in load_report(path)}
        for record in records:
            r={k:record[k] for k in FIELDS}
            if r['reason']!='provider_fasta_file_not_found':raise ValueError('Unsupported missing-FASTA reason')
            r['taxon']=str(r['taxon']);r['length']=int(r['length'])
            key=(r['taxon'],r['scaffold']);previous=rows.get(key)
            if previous is None or datetime.datetime.fromisoformat(r['checked_at'])>=datetime.datetime.fromisoformat(previous['checked_at']):
                rows[key]=r
        fd,name=tempfile.mkstemp(prefix='.missing-',dir=path.parent)
        try:
            with os.fdopen(fd,'w') as f:
                writer=csv.DictWriter(f,fieldnames=FIELDS,delimiter='\t');writer.writeheader()
                writer.writerows(rows[k] for k in sorted(rows));f.flush();os.fsync(f.fileno())
            os.replace(name,path)
        finally:Path(name).unlink(missing_ok=True)
    return list(rows.values())


def validate_missing(records,entries,messages=None):
    wanted={(str(e['taxon']),e['scaffold']):e for e in entries};found={}
    for r in records:
        key=(str(r['taxon']),r['scaffold'])
        if key not in wanted or key in found or int(r['length'])!=wanted[key]['length']:
            raise ValueError('Missing-FASTA report has unexpected, duplicate or conflicting scaffold identity')
        if r['reason']!='provider_fasta_file_not_found' or (messages is not None and r['provider_message'] not in messages):
            raise ValueError('Missing-FASTA report contains an unrecognized provider response')
        found[key]=r
    return found


def verified_entries(directory,entries):
    """Validate the requested/DNA/unavailable partition of a completed transfer."""
    directory=Path(directory);receipt=json.loads((directory/'download_verified.json').read_text())
    count=receipt.get('unavailable_scaffolds',0);records=load_report(directory/'unavailable_scaffolds.tsv') if count else []
    missing=validate_missing(records,entries)
    if len(missing)!=count:raise ValueError('Completed transfer missing count disagrees with report')
    if count and hashlib.sha256((directory/'unavailable_scaffolds.tsv').read_bytes()).hexdigest()!=receipt['unavailable_report_sha256']:
        raise ValueError('Completed missing-FASTA report checksum failed')
    available=[e for e in entries if (str(e['taxon']),e['scaffold']) not in missing]
    if len(available)!=receipt['scaffolds']:raise ValueError('Completed transfer DNA count disagrees with requested partition')
    return available,missing
