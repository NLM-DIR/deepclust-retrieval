#!/usr/bin/env python3
"""Launch resumable, independent retrieval workers for every prepared source."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

from scripts.deepclust.common.script_config import ArgumentParser, configuration_arguments
import csv
import fcntl
import json
from pathlib import Path
from scripts.deepclust.paths import script_path
import subprocess
import sys

from scripts.deepclust.common.nucleotide_common import SOURCES, write_json


NR_PATHS = ('accessions', 'cache', 'public_cache', 'output', 'connection_script',
            'sql_client', 'fetcher', 'fetcher_config', 'site_config')
NR_SETTINGS = ('server', 'database', 'links_database', 'user', 'batch_size', 'query_timeout',
               'fetch_timeout', 'workers')


def plans(args):
    """Validate every route before any worker is started or log is created."""
    root=args.root.resolve();scripts=Path(__file__).resolve().parent;result={}
    for source in SOURCES:
        directory=root/source
        if not (directory/'proteins.tsv').exists():continue
        locks=[directory/'worker.lock']
        if source=='jgi':
            if args.img_config is None:
                raise ValueError('JGI requires --img-config for retrieve_img_batch.py; --project-cache alone is not a retrieval configuration')
            cfg=json.loads(args.img_config.read_text())
            if Path(cfg['input']).resolve() != directory/'hits.tsv':
                raise ValueError('IMG config input must be this prepared run\'s jgi/hits.tsv')
            if args.project_cache is not None and Path(cfg['project_cache']).resolve()!=args.project_cache.resolve():
                raise ValueError('--project-cache conflicts with IMG config')
            locks.append(Path(cfg['output']).resolve()/'worker.lock')
            command=[sys.executable,'-u',str(script_path('retrieve_img_batch.py')),
                     '--config',str(args.img_config.resolve())]
        elif source=='nr':
            if args.nr_config is None:
                raise ValueError('NR requires --nr-config for the internal/public mapping and retrieval route')
            cfg=json.loads(args.nr_config.read_text())
            unknown=set(cfg)-set(NR_PATHS)-set(NR_SETTINGS)
            missing=set(NR_PATHS)-set(cfg)
            if unknown or missing:
                raise ValueError(f'NR config has missing keys {sorted(missing)} or unsupported keys {sorted(unknown)}')
            with (directory/'proteins.tsv').open() as f:
                expected={r['protein_id'].removeprefix('NR_') for r in csv.DictReader(f,delimiter='\t')}
            selected={s.strip().removeprefix('NR_') for s in Path(cfg['accessions']).read_text().splitlines() if s.strip()}
            if not expected or selected!=expected:
                raise ValueError('NR accession list must cover exactly all proteins in this prepared run')
            command=[sys.executable,'-u',str(script_path('nr_internal_id.py')),'--root',str(root),'--update-run']
            for key in NR_PATHS:
                command.extend(['--'+key.replace('_','-'),str(Path(cfg[key]).resolve())])
            for key in NR_SETTINGS:
                if key in cfg:command.extend(['--'+key.replace('_','-'),str(cfg[key])])
            command.extend(configuration_arguments(args))
        else:
            command=[sys.executable,'-u',str(script_path('retrieve_'+source+'_contigs.py')),'--root',str(root)]
            if source=='mgnify':
                if args.mgnify_cache is None:raise ValueError('--mgnify-cache is required for MGnify')
                command.extend(['--mgnify-cache',str(args.mgnify_cache.resolve())])
            command.extend(configuration_arguments(args))
        result[source]=dict(command=command,lock_paths=[str(p) for p in locks],log=str(directory/'worker.log'))
    return result


def worker_active(paths):
    for path in paths:
        if not Path(path).exists():continue
        with Path(path).open('a') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:return True
    return False


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--project-cache',type=Path,help='Optional compatibility check against the IMG config; does not select an older route')
    parser.add_argument('--img-config',type=Path,help='Required for JGI: current retrieve_img_batch.py JSON configuration')
    parser.add_argument('--nr-config',type=Path,help='Required for NR: external internal/public route paths and settings')
    parser.add_argument('--mgnify-cache',type=Path,help='Required when the prepared set includes MGnify')
    parser.add_argument('--dry-run',action='store_true',help='Validate and print worker commands without starting jobs')
    args = parser.parse_args()
    try:planned=plans(args)
    except (ValueError,KeyError,OSError,TypeError) as error:parser.error(str(error))
    if args.dry_run:
        print(json.dumps(planned,indent=2));return
    launched = {}
    for source,plan in planned.items():
        # The selected workers also acquire their own locks before mutating state.
        if worker_active(plan['lock_paths']):
            launched[source]=dict(status='already_running');continue
        command=plan['command']
        with Path(plan['log']).open('a') as log:
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                       start_new_session=True)
        launched[source] = dict(pid=process.pid, command=command)
    write_json(args.root / 'launch.json', launched)
    print(launched)


if __name__ == '__main__':
    main()
