"""Read current IMG queue/index and MGnify retrieval totals without changing state."""

import argparse
import datetime
import json
from pathlib import Path
import sqlite3

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--run-root',type=Path,required=True)
p.add_argument('--img-cache',type=Path,required=True)
a=p.parse_args()
def connect(path):
    return sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)
q=connect(a.img_cache/'restoration_queue.sqlite')
counts={};sizes={}
for state,metadata in q.execute('SELECT state,metadata FROM files'):
    counts[state]=counts.get(state,0)+1
    sizes[state]=sizes.get(state,0)+json.loads(metadata)['bytes']
q.close()
c=connect(a.img_cache/'cache.sqlite')
indexes=c.execute("SELECT COUNT(DISTINCT i.project_key) FROM indexes i JOIN files f ON f.version_key=i.nucleotide_version WHERE i.status='complete' AND f.state='complete' AND f.role='nucleotide'").fetchone()[0]
c.close()
m=connect(a.run_root/'mgnify/state.sqlite')
mg=dict(m.execute('SELECT status,COUNT(*) FROM tasks GROUP BY status'))
contigs=m.execute('SELECT COUNT(*) FROM contigs').fetchone()[0]
m.close()
print(json.dumps(dict(updated=datetime.datetime.now().astimezone().isoformat(),
                     img=dict(files=counts,bytes=sizes,full_project_indexes=indexes),
                     mgnify=dict(proteins=mg,full_contigs=contigs))))
