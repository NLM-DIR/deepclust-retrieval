"""External IMG retry settings and sanitized request-event logging."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import json
import os
from pathlib import Path
import threading

from scripts.deepclust.common.nucleotide_common import now
from scripts.deepclust.common.script_config import default_value

_log_lock = threading.Lock()
TRANSIENT = frozenset(('network_error','service_unavailable'))


def retry_delays(cfg, option):
    delays=tuple(cfg[option] if option in cfg else default_value(__file__,option))
    if any(not isinstance(x,(int,float)) or x < 0 for x in delays):
        raise ValueError('Retry delays must be nonnegative seconds')
    return delays


def configure(web, cfg):
    web.retry_delays = retry_delays(cfg,'retry_delays_seconds')
    if 'request_deadline_seconds' in cfg:
        deadline = cfg['request_deadline_seconds']
        if not isinstance(deadline, (int, float)) or deadline <= 0:
            raise ValueError('Total request deadline must be positive')
        web.request_deadline_seconds = deadline
    if cfg.get('request_log'):
        path = Path(cfg['request_log'])
        path.parent.mkdir(parents=True, exist_ok=True)
        def observer(event):
            # ImgWeb supplies sanitized URLs and error class names, never headers.
            line = (json.dumps(dict(event,logged=now()))+'\n').encode()
            with _log_lock:
                fd = os.open(path,os.O_WRONLY | os.O_CREAT | os.O_APPEND,0o600)
                try:
                    if os.write(fd,line) != len(line):
                        raise OSError('Incomplete request-event log write')
                finally:os.close(fd)
        web.observer = observer
    return web
