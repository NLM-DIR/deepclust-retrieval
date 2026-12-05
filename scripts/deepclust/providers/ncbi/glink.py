"""Batch GI-to-GI links through the NCBI GLink service."""
import json
import urllib.request


def fetch_links(url, source_db, target_db, uids, timeout, batch_size=3000):
    """Return (source GI, target GI, from-start, from-stop, to-start, to-stop).

    Coordinates are returned exactly as provided by GLink. An empty linkset is
    distinct from an HTTP, JSON, or service error, which raises an exception.
    """
    if not 1 <= batch_size <= 3000:
        raise ValueError('GLink batch size must be between 1 and 3000')
    ids = list(dict.fromkeys(str(x) for x in uids))
    if any(not x.isdigit() for x in ids):
        raise ValueError('GLink requires numeric GIs')
    out = []
    for start in range(0, len(ids), batch_size):
        chunk = ids[start:start + batch_size]
        payload = {'links': {'linknames': [source_db + '_' + target_db]},
                   'fetch': {'type': 'linksets', 'score': 'true', 'posinfo': 'true'},
                   'uids': [{source_db: x} for x in chunk]}
        req = urllib.request.Request(url, data=json.dumps(payload).encode(), method='POST',
                  headers={'Accept': 'application/json', 'Content-Type': 'application/json'})
        with urllib.request.urlopen(req, timeout=timeout) as response:
            data = json.load(response)
        if data.get('success') is not True or not isinstance(data.get('result', {}).get('linksets'), list):
            raise RuntimeError('GLink response indicates an error or lacks linksets')
        for group in data['result']['linksets']:
            sources = [str(u[source_db]) for u in group.get('uids', []) if source_db in u]
            if not sources or any(x not in chunk for x in sources):
                raise ValueError('Unexpected GLink source GI')
            for link in group.get('links', []):
                if link.get('linkname') != source_db + '_' + target_db:
                    raise ValueError('Unexpected GLink link type')
                for target in link.get('uids', []):
                    uid = str(target[target_db])
                    if not uid.isdigit():
                        raise ValueError('Invalid GLink target GI')
                    fields = tuple(str(target.get(k, '')) for k in
                                   ('fromUidStart', 'fromUidStop', 'toUidStart', 'toUidStop'))
                    out.extend((source, uid, *fields) for source in sources)
        # The service omits source GIs with no links from a successful response.
    return out
