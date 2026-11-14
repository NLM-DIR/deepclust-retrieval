"""Read IMG paginated JSON tables from their HTML data-source controls."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import html,json,re
from urllib.parse import parse_qsl,urlencode,urljoin,urlsplit,urlunsplit
from scripts.deepclust.common.nucleotide_common import Unresolved

def table_records(web, text, url):
    # These are the literal data-source URL and initial request that the page
    # gives its own YUI table. Session/cache query values stay in memory only.
    source = re.search(r'new\s+YAHOO\.util\.DataSource\(\s*["\']([^"\']+)', text)
    initial = re.search(r'initialRequest\s*:\s*["\']([^"\']*)', text)
    if not source:
        # An HTTP-200 response can terminate at the Loading/content prefix.
        # A truncated response must never be treated as an empty mapping table.
        if re.search(r'<div\s+id=["\']content_other["\']>\s*$', text, re.I):
            raise Unresolved('service_unavailable', 'IMG returned a truncated Loading page without table data')
        raise Unresolved('html_table_unrecognized', 'IMG returned no recognizable paginated table')
    target = urljoin(url, html.unescape(source[1])) + (html.unescape(initial[1]) if initial else '')
    records = []
    while True:
        body, _ = web.request('get', target)
        try:
            data = json.loads(body)
            batch = data['records']
            total = int(data.get('totalRecords', len(batch)))
        except (ValueError, KeyError, TypeError):
            raise Unresolved('html_table_unrecognized', 'IMG table did not return its expected JSON records') from None
        if not isinstance(batch, list):
            raise Unresolved('html_table_unrecognized', 'IMG records are not a list')
        records.extend(batch)
        if len(records) >= total:
            return records
        parts = urlsplit(target)
        query = dict(parse_qsl(parts.query, keep_blank_values=True))
        if not batch or 'startIndex' not in query or 'results' not in query:
            raise Unresolved('html_table_incomplete', 'Table pagination controls are missing or incomplete')
        query['startIndex'] = str(int(query['startIndex']) + len(batch))
        target = urlunsplit((parts.scheme, parts.netloc, parts.path, urlencode(query), ''))
