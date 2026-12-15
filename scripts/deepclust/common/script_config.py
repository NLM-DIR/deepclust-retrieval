"""External CLI defaults and source-release metadata for DeepClust tools."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys


def _option_path(flag,arguments=None):
    arguments=list(sys.argv[1:] if arguments is None else arguments)
    for index,item in enumerate(arguments):
        if item.startswith(flag+'='):return Path(item.split('=',1)[1]).resolve()
        if item==flag:
            if index+1>=len(arguments):raise ValueError(flag+' requires a file path')
            return Path(arguments[index+1]).resolve()
    return None


def _merge(base,override):
    result=dict(base)
    for key,value in override.items():
        result[key]=_merge(result[key],value) if isinstance(value,dict) and isinstance(result.get(key),dict) else value
    return result


@lru_cache(maxsize=None)
def _load(filename,override_path=None):
    base=json.loads((Path(__file__).resolve().parents[1] / filename).read_text())
    return _merge(base,json.loads(Path(override_path).read_text())) if override_path else base


def default_value(script,option):
    return _load('runtime_defaults.json',_option_path('--defaults-file'))[Path(script).name][option]


def source_setting(script,key,*,overrides=None):
    return _load('source_releases.json',overrides or _option_path('--sources-file'))[Path(script).name][key]


def configuration_arguments(args):
    result=[]
    for name,flag in [('defaults_file','--defaults-file'),('sources_file','--sources-file')]:
        value=getattr(args,name,None)
        if value is not None:result.extend([flag,str(Path(value).resolve())])
    return result


class ArgumentParser(argparse.ArgumentParser):
    def __init__(self,*args,source_id=None,**kwargs):
        self.source_id=Path(source_id or sys.argv[0]).name
        super().__init__(*args,**kwargs)
        self.add_argument('--defaults-file',type=Path,help='External runtime-default overrides; bundled runtime_defaults.json otherwise')
        self.add_argument('--sources-file',type=Path,help='External source-release overrides; bundled source_releases.json otherwise')

    def parse_known_args(self,args=None,namespace=None):
        # Also support library callers passing argv explicitly rather than sys.argv.
        path=_option_path('--defaults-file',args)
        if path:
            values=_load('runtime_defaults.json',path).get(self.source_id,{})
            for action in self._actions:
                if not action.required and action.dest in values:
                    action.default=values[action.dest]
        return super().parse_known_args(args,namespace)
