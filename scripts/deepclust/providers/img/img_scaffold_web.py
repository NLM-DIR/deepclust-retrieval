"""Follow IMG's own gene/scaffold links and full-DNA export controls.

This is an HTML adapter, not a claimed public IMG sequence API. Unknown layouts
fail closed. No scaffold identifier or export endpoint is guessed.
"""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

from html.parser import HTMLParser
from http.cookiejar import LoadError, MozillaCookieJar
import io
from pathlib import Path
import re
import time
import warnings
from urllib.parse import parse_qs, urlencode, urljoin, urlsplit, urlunsplit

import requests
import signal
import threading

from scripts.deepclust.common.nucleotide_common import Unresolved, fasta_records, validate_nucleotide


def safe_url(url):
    parts = urlsplit(url)
    allowed = {'section', 'page', 'taxon_oid', 'gene_oid', 'scaffold_oid', 'scaffold_id', 'data_type'}
    query = [(k, v) for k, values in parse_qs(parts.query).items() if k in allowed for v in values]
    netloc = parts.netloc.rsplit('@', 1)[-1]
    return urlunsplit((parts.scheme, netloc, parts.path, urlencode(query), ''))


class Page(HTMLParser):
    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.links, self.rows, self.forms, self.pres = [], [], [], []
        self._link = self._row = self._cell = self._form = self._pre = self._button = None
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == 'a' and a.get('href'):
            self._link = dict(href=a['href'], text='')
        if tag == 'tr':
            self._row = dict(cells=[], links=[])
        if tag in ('td', 'th') and self._row is not None:
            self._cell = ''
        if tag == 'form':
            self._form = dict(action=a.get('action', ''), method=a.get('method', 'get').lower(),
                              fields=[], buttons=[], file_fields=[], choices=[])
        if tag == 'input' and self._form is not None:
            kind = a.get('type', 'text').lower()
            if kind == 'file' and a.get('name'):
                self._form['file_fields'].append(a['name'])
            if kind in ('checkbox','radio') and a.get('name'):
                self._form['choices'].append(dict(name=a['name'],value=a.get('value',''),checked='checked' in a))
            if kind in ('submit', 'button'):
                self._form['buttons'].append(dict(name=a.get('name'), value=a.get('value', ''), onclick=a.get('onclick')))
            elif a.get('name') and kind not in ('file', 'reset', 'password') and 'disabled' not in a:
                if kind not in ('checkbox', 'radio') or 'checked' in a:
                    self._form['fields'].append((a['name'], a.get('value', '')))
        if tag == 'button' and self._form is not None:
            self._button = dict(name=a.get('name'), value=a.get('value'), text='', onclick=a.get('onclick'))
        if tag in ('pre', 'textarea'):
            self._pre = ''

    def handle_data(self, text):
        if self._link is not None:
            self._link['text'] += text
        if self._cell is not None:
            self._cell += text
        if self._pre is not None:
            self._pre += text
        if self._button is not None:
            self._button['text'] += text

    def handle_endtag(self, tag):
        if tag == 'a' and self._link is not None:
            self.links.append(self._link)
            if self._row is not None:
                self._row['links'].append(self._link)
            self._link = None
        if tag in ('td', 'th') and self._row is not None and self._cell is not None:
            self._row['cells'].append(' '.join(self._cell.split()))
            self._cell = None
        if tag == 'tr' and self._row is not None:
            self.rows.append(self._row)
            self._row = None
        if tag == 'button' and self._button is not None and self._form is not None:
            if self._button['value'] is None:
                self._button['value'] = self._button['text']
            self._form['buttons'].append(self._button)
            self._button = None
        if tag == 'form' and self._form is not None:
            self.forms.append(self._form)
            self._form = None
        if tag in ('pre', 'textarea') and self._pre is not None:
            self.pres.append(self._pre)
            self._pre = None


def scaffold_links(page, base_url, taxon):
    links = {}
    for row in page.rows:
        if not row['cells'] or not re.fullmatch(r'(?:Scaffold|Contig)(?:\s+(?:ID|Name|OID|Source))?\s*:?', row['cells'][0], re.I):
            continue
        for link in row['links']:
            url = urljoin(base_url, link['href'])
            query = parse_qs(urlsplit(url).query)
            scaffold = (query.get('scaffold_oid') or query.get('scaffold_id') or [None])[0]
            if not scaffold:
                continue
            if query.get('taxon_oid', [str(taxon)]) != [str(taxon)]:
                raise Unresolved('mapping_taxon_mismatch', 'Scaffold link belongs to another IMG taxon')
            if query.get('data_type', ['assembled']) != ['assembled']:
                raise Unresolved('not_assembled', 'Unassembled reads are not full assembly scaffolds')
            lengths = {int(x.replace(',', '')) for x in re.findall(r'\(([\d,]+)\s*(?:bp|nt)\)', link['text'], re.I)}
            if query.get('seq_length'):
                lengths.add(int(query['seq_length'][0]))
            if len(lengths) > 1:
                raise Unresolved('scaffold_length_mismatch', 'Scaffold Source link has conflicting full lengths')
            links[(scaffold, url)] = dict(scaffold=scaffold, url=url, length=next(iter(lengths)) if lengths else None)
    if not links:
        raise Unresolved('mapping_interface_unrecognized', 'No explicit scaffold link in the gene detail table')
    return list(links.values())


def check_gene_identity(page, gene):
    for row in page.rows:
        if len(row['cells']) >= 2 and re.fullmatch(r'(?:Gene ID|Gene OID|Locus Tag)\s*:?', row['cells'][0], re.I):
            if row['cells'][1] == gene:
                return
    raise Unresolved('gene_identity_unverified', 'Gene detail table does not explicitly identify the requested gene')


def gene_taxon(page):
    candidates = set()
    for row in page.rows:
        if len(row['cells']) < 2 or not re.fullmatch(r'(?:Genome|Genome ID|Taxon ID|Taxon OID)\s*:?', row['cells'][0], re.I):
            continue
        if row['cells'][1].isdigit():
            candidates.add(row['cells'][1])
        for link in row['links']:
            candidates.update(parse_qs(urlsplit(link['href']).query).get('taxon_oid', []))
    if len(candidates) != 1 or not next(iter(candidates)).isdigit():
        raise Unresolved('taxon_ambiguous', 'Gene detail page does not identify one IMG taxon')
    return next(iter(candidates))


def scaffold_length(page):
    values = set()
    for row in page.rows:
        if len(row['cells']) < 2:
            continue
        if re.fullmatch(r'(?:Sequence Length|Scaffold Length|Length)(?:\s*\((?:bp|nt)\))?\s*:?', row['cells'][0], re.I):
            value = re.fullmatch(r'([\d,]+)(?:\s*(?:bp|nt|bases|base pairs))?', row['cells'][1], re.I)
            if value:
                values.add(int(value[1].replace(',', '')))
    if len(values) != 1 or next(iter(values)) <= 0:
        raise Unresolved('scaffold_length_required', 'Cannot establish the official full scaffold length')
    return next(iter(values))


def is_dna_control(label):
    return bool(re.search(r'(?:fasta.*(?:nucleic|nucleotide|dna)|(?:nucleic|nucleotide|dna).*?(?:fasta|sequence|file)|view\s+dna)', label, re.I)) and not re.search(r'protein|amino|cds|gene sequence', label, re.I)


def export_control(page, url, length):
    candidates = []
    for link in page.links:
        if is_dna_control(link['text']):
            candidates.append(('get', urljoin(url, link['href']), []))
    for form in page.forms:
        for button in form['buttons']:
            if not is_dna_control(button.get('text', '') + ' ' + button['value']):
                continue
            if button.get('onclick'):
                continue  # Never execute or guess JavaScript-driven requests.
            fields = list(form['fields'])
            if button.get('name'):
                fields.append((button['name'], button['value']))
            candidates.append((form['method'], urljoin(url, form['action']), fields))
    unique = {(method, target, tuple(fields)) for method, target, fields in candidates}
    if len(unique) != 1:
        raise Unresolved('export_interface_unrecognized', 'Expected one explicit full-scaffold DNA export control')
    method, target, fields = unique.pop()
    params = list(fields) + [(k, v) for k, values in parse_qs(urlsplit(target).query).items() for v in values]
    # A displayed DNA region must cover the entire scaffold, never only a CDS/window.
    for name, value in params:
        normalized = re.sub('[^a-z]', '', name.lower())
        if normalized in ('start', 'startcoord', 'startpos', 'startposition') and value != '1':
            raise Unresolved('partial_scaffold_export', 'Export start is not position 1')
        if normalized in ('end', 'endcoord', 'endpos', 'endposition') and value != str(length):
            raise Unresolved('partial_scaffold_export', 'Export end is not the full scaffold length')
    if method not in ('get', 'post'):
        raise Unresolved('export_interface_unrecognized', 'Unsupported form method')
    return method, target, list(fields)


def selected_fasta(text, scaffold, taxon, expected_length):
    candidates = [text] if text.lstrip().startswith('>') else Page(text).pres
    for candidate in candidates:
        if not candidate.lstrip().startswith('>'):
            continue
        records = list(fasta_records(io.StringIO(candidate.strip() + '\n')))
        if len(records) != 1:
            raise Unresolved('unexpected_fasta_records', 'Selected-scaffold export must contain exactly one record')
        header, sequence = records[0]
        tokens = header.split()
        valid_id = tokens[0] == scaffold or tokens[:3] == [str(taxon), 'assembled', scaffold]
        if not valid_id:
            raise Unresolved('scaffold_identity_mismatch', 'FASTA header does not identify the selected scaffold')
        try:
            validate_nucleotide(sequence)
        except ValueError:
            raise Unresolved('invalid_nucleotide_export', 'Export is not a valid nucleotide sequence') from None
        if len(sequence) != expected_length:
            raise Unresolved('partial_scaffold_export', 'FASTA length does not equal the official full scaffold length')
        return sequence.upper()
    return None


class ImgWeb:
    def __init__(self, base_url, cookie_file, timeout, max_hops, settings, request_interval, session=None):
        self.base_url, self.timeout, self.max_hops, self.settings = base_url, timeout, max_hops, settings
        self.request_interval, self.last_request = request_interval, 0
        self.session = session or requests.Session()
        if cookie_file:
            cookie_file = Path(cookie_file)
            if cookie_file.stat().st_mode & 0o077:
                raise ValueError('IMG cookie file must be private (chmod 600)')
            lines = cookie_file.read_text().splitlines()
            for line in lines:
                if not line.strip() or line.startswith('#') and not line.startswith('#HttpOnly_'):
                    continue
                fields = line.removeprefix('#HttpOnly_').split('\t')
                if len(fields) != 7 or fields[1] not in ('TRUE', 'FALSE') or fields[3] not in ('TRUE', 'FALSE') or fields[4] and not fields[4].isdigit():
                    raise ValueError('Invalid Netscape cookie-jar format; cookie contents are not logged')
            cookies = MozillaCookieJar(str(cookie_file))
            try:
                with warnings.catch_warnings(record=True):
                    cookies.load(ignore_discard=True, ignore_expires=False)
            except (LoadError, ValueError, OSError):
                raise ValueError('Cannot load private IMG cookie jar; cookie contents are not logged') from None
            self.session.cookies.update(cookies)

    def request(self, method, url, fields=(), files=None):
        query = parse_qs(urlsplit(url).query, keep_blank_values=True)
        for name, value in fields:
            query.setdefault(name, []).append(str(value))
        if query.get('section') == ['MetaGeneDetail'] and query.get('page') == ['metaGeneDetail']:
            taxa = query.get('taxon_oid', [])
            if len(taxa) != 1 or not taxa[0].isdigit():
                raise Unresolved('taxon_required',
                    'IMG metagenome detail lookup requires a verified numeric taxon; resolve the project first')
        # Reads and the explicit full-FASTA export are safe to repeat. Cart
        # mutations reconcile membership in the caller before a retry.
        delays = iter(getattr(self,'retry_delays',()))
        retryable_read = method.lower()=='get' or (method.lower()=='post' and
            any(name=='_section_ScaffoldCart_exportFasta' for name,value in fields))
        attempt = 1
        while True:
            try:
                return self._bounded_request_once(method,url,fields,files)
            except Unresolved as error:
                if not retryable_read or error.reason not in ('network_error','service_unavailable'):
                    raise
                delay = next(delays,None)
                if delay is None: raise
                observer = getattr(self,'observer',None)
                if observer:
                    observer(dict(event='retry_wait',method=method,url=safe_url(url),
                        reason=error.reason,error_detail=error.detail,attempt=attempt,
                        next_attempt=attempt+1,delay_seconds=delay))
                time.sleep(delay)
                attempt += 1

    def _bounded_request_once(self, method, url, fields, files):
        deadline = getattr(self, 'request_deadline_seconds', None)
        if deadline is None:
            return self._request_once(method, url, fields, files)
        if threading.current_thread() is not threading.main_thread():
            raise ValueError('Total IMG request deadlines require an isolated process or main thread')
        def expired(signum, frame):
            if getattr(self, 'observer', None):
                self.observer(dict(event='request_deadline', method=method, url=safe_url(url), seconds=deadline))
            raise Unresolved('network_error', 'Total IMG request deadline exceeded')
        previous = signal.signal(signal.SIGALRM, expired)
        timer = signal.setitimer(signal.ITIMER_REAL, deadline)
        try:
            return self._request_once(method, url, fields, files)
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)
            if timer[0]: signal.setitimer(signal.ITIMER_REAL, *timer)

    def _request_once(self, method, url, fields=(), files=None):
        origin = urlsplit(self.base_url)
        for _ in range(self.max_hops + 1):
            target = urlsplit(url)
            if (target.scheme, target.netloc) != (origin.scheme, origin.netloc) or target.username or target.password:
                raise Unresolved('external_redirect', 'IMG request leaves the configured origin; sign in using a browser')
            try:
                delay = self.request_interval - (time.monotonic() - self.last_request)
                if delay > 0:
                    time.sleep(delay)
                self.last_request = time.monotonic()
                observer = getattr(self, 'observer', None)
                event = dict(method=method,url=safe_url(url),
                             action=next((n for n,v in fields if n.startswith('_section_')), ''))
                started = time.monotonic()
                if observer:
                    observer(dict(event,event='request_started'))
                response = self.session.request(method, url, params=fields if method == 'get' else None,
                    data=fields if method == 'post' else None, files=files if method == 'post' else None,
                    timeout=self.timeout, allow_redirects=False)
                if observer:
                    observer(dict(event,event='request_finished',status=response.status_code,
                                  seconds=round(time.monotonic()-started,3),bytes=len(response.content)))
            except requests.RequestException as error:
                if getattr(self,'observer',None):
                    self.observer(dict(event,event='request_failed',error_type=type(error).__name__,
                                       seconds=round(time.monotonic()-started,3)))
                raise Unresolved('network_error', type(error).__name__) from None
            try:
                if response.status_code in (301, 302, 303, 307, 308):
                    url = urljoin(url, response.headers.get('Location', ''))
                    if response.status_code in (301, 302, 303):
                        method, fields = 'get', []
                        files = None
                    continue
                text = response.text
                if response.status_code in (401, 403) or 'cf-chl-' in text or '<title>Just a moment' in text:
                    raise Unresolved('browser_auth_required', 'IMG sign-in/browser session required; no challenge bypass attempted')
                if response.status_code != 200:
                    raise Unresolved('service_unavailable' if response.status_code == 429 or response.status_code >= 500 else
                                     'http_error', 'IMG returned HTTP ' + str(response.status_code))
                if re.search(r'''window\s*\.\s*open\s*\(\s*['"]https://auth\.jgi\.doe\.gov/[^'"]*/protocol/openid-connect/auth/''', text):
                    raise Unresolved('browser_auth_required', 'IMG redirected to JGI browser sign-in; renew the saved browser session')
                if 'jgi_sso' in text and ('IMG/M (no login)' in text or 'JGI ORCID Sign In' in text):
                    raise Unresolved('browser_auth_required', 'IMG returned the sign-in page rather than data')
                if re.search(r'Status:\s*5\d\d\b', text, re.I) and re.search(r'Software error\s*:', text, re.I):
                    raise Unresolved('server_application_error',
                        'IMG returned an embedded server error despite HTTP 200; this is not a gene/scaffold absence result')
                return text, response.url
            finally:
                response.close()
        raise Unresolved('redirect_limit', 'Too many IMG redirects')

    def retrieve(self, taxon, gene):
        kind = 'numeric_gene_query' if gene.isdigit() else 'metagenome_gene_query'
        query = {k: v.format(taxon=taxon, gene=gene) for k, v in self.settings[kind].items()}
        gene_url = self.base_url + '?' + urlencode(query)
        text, gene_url = self.request('get', gene_url)
        gene_page = Page(text)
        check_gene_identity(gene_page, gene)
        if taxon is None:
            taxon = gene_taxon(gene_page)
        links = scaffold_links(gene_page, gene_url, taxon)
        records = []
        for link in links:
            text, scaffold_url = self.request('get', link['url'])
            length = scaffold_length(Page(text))
            sequence = None
            for _ in range(self.max_hops):
                sequence = selected_fasta(text, link['scaffold'], taxon, length)
                if sequence is not None:
                    break
                method, url, fields = export_control(Page(text), scaffold_url, length)
                text, scaffold_url = self.request(method, url, fields)
            if sequence is None:
                sequence = selected_fasta(text, link['scaffold'], taxon, length)
            if sequence is None:
                raise Unresolved('export_interface_unrecognized', 'No validated full-scaffold FASTA returned')
            records.append(dict(taxon=taxon, scaffold=link['scaffold'], sequence=sequence, length=length,
                source=safe_url(scaffold_url), evidence=dict(method='IMG_gene_detail_scaffold_link_and_full_DNA_export',
                gene_url=safe_url(gene_url), scaffold_url=safe_url(link['url']))))
        return records
