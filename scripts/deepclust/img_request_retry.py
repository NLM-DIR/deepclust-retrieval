"""External IMG retry settings and sanitized request-event logging."""
import json
import os
from pathlib import Path
import threading

from nucleotide_common import now

_log_lock = threading.Lock()
TRANSIENT = frozenset(('network_error','service_unavailable'))


def configure(web, cfg):
    delays = tuple(cfg.get('retry_delays_seconds', ()))
    if any(not isinstance(x,(int,float)) or x < 0 for x in delays):
        raise ValueError('Retry delays must be nonnegative seconds')
    web.retry_delays = delays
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
