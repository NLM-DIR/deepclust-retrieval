"""Shared full-scaffold nucleotide objects, independent of retrieval batches."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import hashlib
from scripts.deepclust.common.fasta_storage import open_source, write_record
import io
import os
from pathlib import Path
import sqlite3
import tempfile

from scripts.deepclust.common.nucleotide_common import fasta_records,validate_nucleotide,now


class ContigCache:
    def __init__(self,database,objects,timeout):
        self.objects=Path(objects);self.objects.mkdir(parents=True,exist_ok=True)
        database=Path(database);database.parent.mkdir(parents=True,exist_ok=True)
        self.db=sqlite3.connect(database,timeout=timeout)
        self.db.row_factory=sqlite3.Row
        self.db.execute('CREATE TABLE IF NOT EXISTS contigs('
            'taxon TEXT,scaffold TEXT,length INTEGER,sequence_sha256 TEXT,'
            'object_sha256 TEXT,object_path TEXT,bytes INTEGER,verified_at TEXT,source TEXT,kind TEXT,'
            'PRIMARY KEY(taxon,scaffold,sequence_sha256))')
        self.db.commit()

    def get(self,taxon,scaffold,length):
        rows=self.db.execute('SELECT * FROM contigs WHERE taxon=? AND scaffold=? AND length=?',
            (str(taxon),scaffold,int(length))).fetchall();found=set()
        for r in rows:
            p=Path(r['object_path'])
            if not p.is_file():continue
            with open_source(p) as handle:data=handle.read()
            if len(data)!=r['bytes'] or hashlib.sha256(data).hexdigest()!=r['object_sha256']:
                raise ValueError('Shared scaffold object checksum failed')
            records=list(fasta_records(io.StringIO(data.decode())))
            if len(records)!=1 or records[0][0]!=str(taxon)+'|'+scaffold or len(records[0][1])!=int(length):
                raise ValueError('Shared scaffold object identity/full length failed')
            seq=records[0][1];validate_nucleotide(seq)
            if hashlib.sha256(seq.encode()).hexdigest()!=r['sequence_sha256']:
                raise ValueError('Shared scaffold sequence checksum failed')
            found.add(seq)
        if len(found)>1:raise ValueError('Conflicting full scaffold versions require explicit resolution')
        return next(iter(found)) if found else None

    def put(self,taxon,scaffold,length,sequence,source,commit=True):
        sequence=sequence.upper();validate_nucleotide(sequence)
        if len(sequence)!=int(length):raise ValueError('Full scaffold length mismatch before publication')
        data=('>'+str(taxon)+'|'+scaffold+'\n'+'\n'.join(sequence[i:i+80] for i in range(0,len(sequence),80))+'\n').encode()
        object_hash=hashlib.sha256(data).hexdigest();sequence_hash=hashlib.sha256(sequence.encode()).hexdigest()
        path=self.objects/object_hash
        if path.exists():
            with open_source(path) as handle:existing=handle.read()
            if existing!=data:raise ValueError('Existing content-addressed scaffold object differs')
        else:
            fd,name=tempfile.mkstemp(prefix='.publish-',dir=self.objects)
            try:
                os.close(fd)
                write_record(name, data)
                os.replace(name,path)
            finally:Path(name).unlink(missing_ok=True)
        def publish():
            self.db.execute('INSERT INTO contigs VALUES (?,?,?,?,?,?,?,?,?,?) '
                'ON CONFLICT(taxon,scaffold,sequence_sha256) DO UPDATE SET verified_at=excluded.verified_at,object_path=excluded.object_path',
                (str(taxon),scaffold,int(length),sequence_hash,object_hash,str(path),len(data),now(),source,'original_scaffold'))
        if commit:
            with self.db:publish()
        else:publish()
        return object_hash

    def close(self):self.db.close()
