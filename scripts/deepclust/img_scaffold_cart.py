"""Use IMG's own Scaffold Cart upload, table and full-scaffold export forms."""

import html
import io
import json
import re
import warnings
from urllib.parse import parse_qsl, urlencode, urljoin, urlsplit, urlunsplit

from img_scaffold_web import Page, safe_url
from nucleotide_common import Unresolved, fasta_records, validate_nucleotide


def table_records(web, text, url):
    # These are the literal data-source URL and initial request that the page
    # gives its own YUI table. Session/cache query values stay in memory only.
    source = re.search(r'new\s+YAHOO\.util\.DataSource\(\s*["\']([^"\']+)', text)
    initial = re.search(r'initialRequest\s*:\s*["\']([^"\']*)', text)
    if not source:
        # An HTTP-200 response can terminate at the Loading/content prefix.
        # It must never prove that a cart was cleared or an upload was absent.
        if re.search(r'\b0\s+scaffolds?\s+in\s+cart\b', text, re.I):
            return []
        if re.search(r'<div\s+id=["\']content_other["\']>\s*$', text, re.I):
            raise Unresolved('service_unavailable', 'IMG returned a truncated Loading page without cart data')
        raise Unresolved('cart_table_unrecognized', 'IMG returned neither a table nor an explicit empty cart')
    target = urljoin(url, html.unescape(source[1])) + (html.unescape(initial[1]) if initial else '')
    records = []
    while True:
        body, _ = web.request('get', target)
        try:
            data = json.loads(body)
            batch = data['records']
            total = int(data.get('totalRecords', len(batch)))
        except (ValueError, KeyError, TypeError):
            raise Unresolved('cart_table_unrecognized', 'IMG cart table did not return its expected JSON records') from None
        if not isinstance(batch, list):
            raise Unresolved('cart_table_unrecognized', 'IMG cart records are not a list')
        records.extend(batch)
        if len(records) >= total:
            return records
        parts = urlsplit(target)
        query = dict(parse_qsl(parts.query, keep_blank_values=True))
        if not batch or 'startIndex' not in query or 'results' not in query:
            raise Unresolved('cart_table_incomplete', 'Cart pagination controls are missing or incomplete')
        query['startIndex'] = str(int(query['startIndex']) + len(batch))
        target = urlunsplit((parts.scheme, parts.netloc, parts.path, urlencode(query), ''))


class ScaffoldSequences(dict):
    def __init__(self, *args, unavailable=None, **kwargs):
        super().__init__(*args, **kwargs)
        self.unavailable = unavailable or {}


def fasta_batch(text, wanted, missing_messages=()):
    candidates = [text] if text.lstrip().startswith('>') else Page(text).pres
    for candidate in candidates:
        if not candidate.lstrip().startswith('>'):
            continue
        found = ScaffoldSequences()
        for header, sequence in fasta_records(io.StringIO(candidate.strip() + '\n')):
            words = header.split()
            matches = [key for key in wanted if words[0] == key[1] or words[:3] == [key[0], 'assembled', key[1]]]
            if len(matches) != 1 or matches[0] in found or matches[0] in found.unavailable:
                raise Unresolved('scaffold_identity_mismatch', 'Export contains an unexpected, duplicate or ambiguous scaffold')
            key = matches[0]
            if sequence in missing_messages:
                found.unavailable[key] = dict(taxon=key[0], scaffold=key[1], length=wanted[key]['length'],
                    reason='provider_fasta_file_not_found', provider_message=sequence)
                continue
            try:
                validate_nucleotide(sequence)
            except ValueError:
                raise Unresolved('invalid_nucleotide_export', 'Cart export is not valid nucleotide FASTA') from None
            if len(sequence) != wanted[key]['length']:
                raise Unresolved('partial_scaffold_export', 'Cart export does not match official full scaffold length')
            found[key] = sequence.upper()
        if set(found) | set(found.unavailable) != set(wanted):
            raise Unresolved('missing_scaffold_export', 'Cart export omitted one or more selected scaffolds')
        return found
    raise Unresolved('export_interface_unrecognized', 'Full-scaffold export did not return FASTA')


def prepare_cart(web, taxon, scaffolds, cleanup=False, upload=True):
    """Upload and verify an exact scaffold selection without exporting sequences."""
    controls = web.settings['scaffold_cart']
    query = urlencode(controls['query'])
    text, url = web.request('get', web.base_url + '?' + query)
    prior = set()
    if cleanup:
        for record in table_records(web, text, url):
            parsed = Page('<form>' + record.get(controls['selection_column'], '') + '</form>')
            prior.update(c['value'] for f in parsed.forms for c in f['choices'] if c['name'] == controls['selection_field'])
    page = Page(text)
    uploads = [(form, button) for form in page.forms if len(form['file_fields']) == 1
              for button in form['buttons'] if button.get('name') == controls['upload_button']]
    wanted = {(str(s.get('taxon', taxon)), s['scaffold']): dict(s) for s in scaffolds}
    if upload:
        if len(uploads) != 1:
            raise Unresolved('cart_upload_unrecognized', 'Expected one IMG scaffold-upload form')
        form, button = uploads[0]
        payload = 'Scaffold ID\n' + ''.join(t + ' assembled ' + s + '\n' for t, s in sorted(wanted))
        fields = list(form['fields']) + [(button['name'], button['value'])]
        text, url = web.request(form['method'], urljoin(url, form['action']), fields,
            {form['file_fields'][0]: ('selected_scaffolds.txt', payload, 'text/plain')})
    page = Page(text)
    selections = {}
    for record in table_records(web, text, url):
        selection = record.get(controls['selection_column'], '')
        parsed = Page('<form>' + selection + '</form>') if isinstance(selection, str) else None
        for choice in parsed.forms[0]['choices'] if parsed and parsed.forms else []:
            if choice['name'] != controls['selection_field']:
                continue
            parts = choice['value'].split()
            key = (parts[0], parts[2]) if len(parts) == 3 and parts[1] == 'assembled' else None
            if key is None and len(parts) == 1 and parts[0].isdigit():
                key = (str(taxon), parts[0])
            if key not in wanted:
                continue
            try:
                length = int(str(record[controls['length_column']]).replace(',', ''))
            except (ValueError, KeyError):
                raise Unresolved('scaffold_length_required', 'Cart row has no valid full scaffold length') from None
            if length <= 0 or wanted[key].get('length') not in (None, length):
                raise Unresolved('scaffold_length_mismatch', 'Gene page and Scaffold Cart lengths disagree')
            wanted[key]['length'] = length
            selections[key] = (choice['name'], choice['value'])
    if set(selections) != set(wanted):
        raise Unresolved('scaffold_not_in_cart', 'Some exact requested scaffold IDs were not returned by the cart')
    return page, url, wanted, selections, prior


def export_cart(web, taxon, scaffolds, cleanup=False):
    controls = web.settings['scaffold_cart']
    limit = controls['max_export_scaffolds']
    if len(scaffolds) > limit:
        records = []
        for start in range(0, len(scaffolds), limit):
            records.extend(export_cart(web, taxon, scaffolds[start:start + limit], cleanup=cleanup))
        return records
    page, url, wanted, selections, prior = prepare_cart(web, taxon, scaffolds, cleanup)
    exports = [(form, button) for form in page.forms for button in form['buttons']
               if button.get('name') == controls['export_button']]
    if len(exports) != 1:
        raise Unresolved('cart_export_unrecognized', 'Expected one normal IMG Scaffold Cart export control')
    form, button = exports[0]
    option = tuple(controls['full_scaffold_option'])
    if option not in form['fields']:
        raise Unresolved('cart_export_unrecognized', 'Full scaffold nucleotide option is not selected')
    fields = [(n, v) for n, v in form['fields'] if n != controls['selection_field']]
    fields.extend(selections[k] for k in sorted(selections))
    fields.append((button['name'], button['value']))
    body, export_url = web.request(form['method'], urljoin(url, form['action']), fields)
    sequences = fasta_batch(body, wanted)
    cleanup_error = None
    if cleanup:
        from img_gene_cart import remove_cart_selections
        try:
            remove_cart_selections(web, controls, {value for _, value in selections.values()} - prior)
        except Unresolved as error:
            cleanup_error = error.reason
            warnings.warn('Validated scaffold export succeeded; cart cleanup failed: ' + error.reason)
    return [dict(taxon=t, scaffold=s, sequence=sequence, length=wanted[(t,s)]['length'],
        source=safe_url(export_url), evidence=dict(method='IMG_live_ScaffoldCart_upload_and_fna_scaffold_export',
            scaffold_url=safe_url(wanted[(t,s)]['url']), cleanup_error=cleanup_error))
            for (t, s), sequence in sorted(sequences.items())]
