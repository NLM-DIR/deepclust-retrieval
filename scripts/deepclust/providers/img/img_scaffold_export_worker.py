#!/usr/bin/env python3
"""One bounded, read-only full-scaffold export in an isolated HTTP process."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import json
import math
import os
from pathlib import Path
import signal

from scripts.deepclust.providers.img.download_img_scaffolds import export_existing,verify_saved,configured_missing_messages
from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb
from scripts.deepclust.providers.img.img_request_retry import configure
from scripts.deepclust.common.nucleotide_common import write_json


def run(cfg):
    # The OS deadline also protects against orphaned children after a controller
    # restart, DNS stalls and responses that trickle bytes past a read timeout.
    signal.signal(signal.SIGALRM,signal.SIG_DFL)
    signal.alarm(math.ceil(cfg['export_timeout_seconds']))
    output=Path(cfg['export_output'])
    try:
        queries=json.loads(Path(cfg['source_settings']).read_text())['img_scaffold_retrieval.py']['queries']
        # The parent owns retry delays; each isolated attempt has one HTTP try.
        attempt=dict(cfg,retry_delays_seconds=[])
        web=configure(ImgWeb(cfg['base_url'],Path(cfg['cookie_file']),tuple(cfg['timeout']),cfg['max_hops'],queries,cfg['request_interval']),attempt)
        entries=cfg['export_entries'];result=export_existing(web,queries['scaffold_cart'],entries,cfg.get('export_request_fields'),configured_missing_messages(cfg))
        available=[e for e in entries if (str(e['taxon']),e['scaffold']) not in result.unavailable]
        temporary=output.with_suffix('.partial')
        with temporary.open('w') as f:
            for e in available:
                seq=result[(e['taxon'],e['scaffold'])];f.write('>'+e['taxon']+'|'+e['scaffold']+'\n')
                for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')
            f.flush();os.fsync(f.fileno())
        verify_saved(temporary,available)
        write_json(Path(str(output)+'.unavailable.json'),list(result.unavailable.values()))
        temporary.replace(output)
        signal.alarm(0)
    except Exception as error:
        write_json(cfg['export_error'],dict(reason=getattr(error,'reason',type(error).__name__),detail=getattr(error,'detail','')))
        raise SystemExit(1) from None


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True)
    run(json.loads(p.parse_args().config.read_text()))
