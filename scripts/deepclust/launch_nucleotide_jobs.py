#!/usr/bin/env python3
"""Launch resumable, independent retrieval workers for every prepared source."""

from script_config import ArgumentParser, default_value, source_setting, configuration_arguments
import argparse
import os
from pathlib import Path
import subprocess
import sys

from nucleotide_common import SOURCES, write_json


def main():
    parser = ArgumentParser(source_id=__file__, description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--project-cache',type=Path,help='Required when the prepared set includes JGI')
    parser.add_argument('--mgnify-cache',type=Path,help='Required when the prepared set includes MGnify')
    args = parser.parse_args()
    if (args.root/'jgi/proteins.tsv').exists() and args.project_cache is None:parser.error('--project-cache is required for JGI')
    if (args.root/'mgnify/proteins.tsv').exists() and args.mgnify_cache is None:parser.error('--mgnify-cache is required for MGnify')
    launched = {}
    for source in SOURCES:
        directory = args.root / source
        if not (directory / 'proteins.tsv').exists():
            continue
        # The worker holds this lock for its lifetime. An active worker must never duplicate downloads.
        import fcntl
        with (directory / 'worker.lock').open('a') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                launched[source] = dict(status='already_running')
                continue
        command = [sys.executable, '-u', str(Path(__file__).parent / ('retrieve_' + source + '_contigs.py')),
                   '--root', str(args.root)]
        if source=='jgi':command.extend(['--project-cache',str(args.project_cache)])
        if source=='mgnify':command.extend(['--mgnify-cache',str(args.mgnify_cache)])
        command.extend(configuration_arguments(args))
        with (directory / 'worker.log').open('a') as log:
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                       start_new_session=True)
        launched[source] = dict(pid=process.pid, command=command)
    write_json(args.root / 'launch.json', launched)
    print(launched)


if __name__ == '__main__':
    main()
