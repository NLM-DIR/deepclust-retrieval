"""Read verified full scaffolds from existing project-cache offsets."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from scripts.deepclust.common.fasta_storage import logical_record
import io
from pathlib import Path

from scripts.deepclust.common.nucleotide_common import fasta_records, validate_nucleotide


def cached_sequence(db, cache, entry):
    taxon = entry['taxon']
    if taxon not in cache:
        rows = db.execute('select project_key from aliases where alias=?', (taxon,)).fetchall()
        cache[taxon] = []
        for (key,) in rows:
            cache[taxon].extend((key, dict(r)) for r in db.execute(
                "select version_key,object_path,bytes from files where project_key=? "
                "and state='complete' and role in ('nucleotide','selected_nucleotide')", (key,)))
    sequences = set()
    for key, source in cache[taxon]:
        record = db.execute('select offset,bytes,length from sequences where project_key=? '
            'and nucleotide_version=? and contig_id=?',
            (key, source['version_key'], entry['scaffold'])).fetchone()
        if not record or record['length'] != entry['length']:
            continue
        path = Path(source['object_path'])
        if not path.is_file() or path.stat().st_size != source['bytes']:
            continue
        data = logical_record(path, record['offset'], record['bytes'])
        records = list(fasta_records(io.StringIO(data.decode())))
        if len(records) != 1 or records[0][0].split()[0] != entry['scaffold'] or len(records[0][1]) != entry['length']:
            raise ValueError('Cached full-contig identity/length failed validation')
        validate_nucleotide(records[0][1])
        sequences.add(records[0][1].upper())
    if len(sequences) > 1:
        raise ValueError('Conflicting cached sequences for the same official scaffold')
    return next(iter(sequences)) if sequences else None

