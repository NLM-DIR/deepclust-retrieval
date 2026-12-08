#!/usr/bin/env python3
"""Prepare an independent optimized hmmscan suffix run from an exact accession."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from scripts.deepclust.search.search_hmm_shards import freeze_run, validate_config, sha
from scripts.deepclust.search.compare_hit_sequence_duplicates import Volume


def prepare(config):
    cfg=json.loads(config.read_text());source=Path(cfg['source_run'])
    original=json.loads((source/'manifest.json').read_text())
    if cfg['engine']!='hmmscan' or original['config']['engine']!='hmmscan':raise ValueError('hmmscan only')
    if cfg['length_limit']!=original['config']['length_limit']:raise ValueError('Length rule differs')
    if sha(cfg['model'])!=sha(source/'model.hmm'):raise ValueError('Model differs')
    if sha(cfg['hmmscan'])!=original['executables']['hmmscan']['sha256']:raise ValueError('HMMER differs')
    model=validate_config(cfg);item=copy.deepcopy(original['volumes'][cfg['source_task']-1])
    if item['prefix']!=cfg['database']:raise ValueError('Source volume differs')
    for fp in item['fingerprints']:
        p=Path(fp['path']);st=p.stat()
        if st.st_size!=fp['bytes'] or st.st_mtime_ns!=fp['mtime_ns']:raise ValueError('Source changed')
        if 'sha256' in fp and sha(p)!=fp['sha256']:raise ValueError('Index changed')
    volume=Volume(item['prefix'],map_sequences=False)
    try:
        oid=volume.find(cfg['start_accession'])
        if oid is None or volume.title(oid)!=cfg['start_accession']:raise ValueError('Accession not found')
        if (oid and volume.title(oid-1)==cfg['start_accession']) or (oid+1<volume.count and volume.title(oid+1)==cfg['start_accession']):
            raise ValueError('Accession is ambiguous')
        count=volume.count-oid
        letters=volume.u32(volume.sequences+4*volume.count)-volume.u32(volume.sequences+4*oid)-count
    finally:volume.close()
    run=Path(cfg['output']);run.mkdir()
    item.update(source_sequences=item['sequences'],source_letters=item['letters'],sequences=count,letters=letters,
                start_accession=cfg['start_accession'],start_oid_zero_based=oid,
                extract_command=[cfg['blastdbcmd'],'-db',str(run/'suffix'),'-entry','all','-outfmt','%f'])
    with tempfile.TemporaryDirectory(prefix='hmm-suffix-prepare-') as tmp:
        alias=Path(tmp)/'suffix.pal'
        alias.write_text('TITLE independent accession suffix\nDBLIST '+json.dumps(item['prefix'])+
                         '\nFIRST_OID '+str(oid+1)+'\nLAST_OID '+str(item['source_sequences'])+'\n')
        probe=Path(tmp)/'probe.pal'
        probe.write_text(alias.read_text().replace('LAST_OID '+str(item['source_sequences']),'LAST_OID '+str(oid+1)))
        name=subprocess.check_output([cfg['blastdbcmd'],'-db',str(probe.with_suffix('')),'-entry','all','-outfmt','%t'],text=True,timeout=60).strip().split()[0]
        if name!=cfg['start_accession']:raise ValueError('BLAST first accession mismatch')
        freeze_run(config,cfg,run,model,[item],count,['hmmscan','blastdbcmd'],
                   [(alias,'suffix.pal'),(source/'manifest.json','source_manifest.json')],
                   'Original physical volume fingerprints and exact accession seek; independent suffix output',
                   'hmmscan native full-model-library statistics')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    prepare(parser.parse_args().config)
