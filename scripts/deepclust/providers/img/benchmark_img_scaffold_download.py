#!/usr/bin/env python3
"""Compare configured export concurrency using real pending downloads, then continue."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import argparse
import json
from pathlib import Path

from scripts.deepclust.providers.img.download_img_scaffolds import download
from scripts.deepclust.common.nucleotide_common import now,write_json


def run(cfg):
    base=json.loads(Path(cfg['base_config']).read_text());results=[]
    try:
        for workers in cfg['worker_levels']:
            trial=dict(base,download_workers=workers,max_batches_this_run=cfg['trial_batches'])
            state=download(trial)
            elapsed=state.get('export_elapsed_seconds',0)
            result=dict(workers=workers,new_scaffolds=state['newly_downloaded_scaffolds'],
                export_seconds=elapsed,scaffolds_per_second=state['newly_downloaded_scaffolds']/elapsed if elapsed else 0,
                saved_scaffolds=state['downloaded_scaffolds'],stage=state['stage'])
            results.append(result);write_json(cfg['report'],dict(updated=now(),results=results))
            print(json.dumps(dict(benchmark=result)),flush=True)
            if state['stage']=='complete':return
        best=max(results,key=lambda r:r['scaffolds_per_second'])
        final=dict(base,download_workers=best['workers']);final.pop('max_batches_this_run',None)
        write_json(cfg['active_config'],final)
        write_json(cfg['report'],dict(completed=now(),results=results,selected_workers=best['workers'],
            active_config=cfg['active_config'],all_samples_saved_to_shared_cache=True))
        download(final)
    except Exception as error:
        write_json(cfg['report'],dict(updated=now(),results=results,failure=getattr(error,'reason',type(error).__name__),
            failure_detail=getattr(error,'detail',''),stopped_on_problem=True))
        status=Path(base['output'])/'status.json'
        state=json.loads(status.read_text()) if status.exists() else {}
        state.update(stage='stopped_on_problem',updated=now(),failure=getattr(error,'reason',type(error).__name__),failure_detail=getattr(error,'detail',''))
        write_json(status,state);raise SystemExit(1) from None


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,required=True)
    run(json.loads(parser.parse_args().config.read_text()))
