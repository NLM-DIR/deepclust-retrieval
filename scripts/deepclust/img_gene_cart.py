"""Batch exact gene-to-scaffold metadata using IMG Gene Cart's own controls."""

from urllib.parse import urlencode, urljoin

from img_scaffold_cart import table_records
from img_scaffold_web import Page, safe_url
from nucleotide_common import Unresolved


def gene_key(value, genome=None):
    parts = str(value).split()
    if len(parts) == 3 and parts[0].isdigit() and parts[1] == 'assembled':
        return parts[0], parts[2]
    if len(parts) == 1 and parts[0].isdigit() and str(genome).isdigit():
        return str(genome), parts[0]
    raise Unresolved('gene_cart_identity_unrecognized', 'Gene Cart row has no exact native gene/taxon identity')


def remove_cart_selections(web, controls, selected):
    if not selected:
        return
    text, url = web.request('get', web.base_url + '?' + urlencode(controls['query']))
    forms = []
    for form in Page(text).forms:
        buttons = [b for b in form['buttons'] if b.get('name') == controls['remove_button']]
        # IMG repeats the same control above and below its table.
        if buttons and all(b == buttons[0] for b in buttons):
            forms.append((form, buttons[0]))
    if len(forms) != 1:
        raise Unresolved('cart_cleanup_unrecognized', 'Normal Remove Selected control was not found')
    form, button = forms[0]
    fields = [(n, v) for n, v in form['fields'] if n != controls['selection_field']]
    fields.extend((controls['selection_field'], value) for value in sorted(selected))
    fields.append((button['name'], button['value']))
    web.request(form['method'], urljoin(url, form['action']), fields)


def map_genes(web, requested):
    controls = web.settings['gene_cart']
    text, url = web.request('get', web.base_url + '?' + urlencode(controls['query']))
    previous = {str(r.get(controls['gene_column'])) for r in table_records(web, text, url)}
    page = Page(text)
    uploads = [(f, b) for f in page.forms if len(f['file_fields']) == 1 for b in f['buttons']
               if b.get('name') == controls['upload_button']]
    if len(uploads) != 1:
        raise Unresolved('gene_cart_upload_unrecognized', 'Normal Gene Cart upload control was not found')
    form, button = uploads[0]
    payload = 'gene_oid\n' + ''.join((gene if gene.isdigit() else str(taxon) + ' assembled ' + gene) + '\n'
                                    for taxon, gene in requested)
    fields = list(form['fields']) + [(button['name'], button['value'])]
    text, url = web.request(form['method'], urljoin(url, form['action']), fields,
        {form['file_fields'][0]: ('selected_genes.txt', payload, 'text/plain')})
    display = [(f, b) for f in Page(text).forms for b in f['buttons'] if b.get('name') == controls['display_button']]
    if not display:
        raise Unresolved('gene_cart_display_unrecognized', 'Normal gene table column selector was not found')
    form, button = display[0]
    fields = list(form['fields'])
    for option in controls['scaffold_options']:
        pair = tuple(option)
        if not any((c['name'], c['value']) == pair for c in form['choices']):
            raise Unresolved('gene_cart_display_unrecognized', 'Scaffold metadata column is not offered by the page')
        if pair not in fields:
            fields.append(pair)
    fields.append((button['name'], button['value']))
    text, url = web.request(form['method'], urljoin(url, form['action']), fields)
    wanted = set(requested)
    result, added, seen = [], set(), set()
    for row in table_records(web, text, url):
        key = gene_key(row.get(controls['gene_column'], ''), row.get(controls['genome_column']))
        if key not in wanted and (None, key[1]) not in wanted:
            continue
        scaffold = str(row.get(controls['scaffold_column'], ''))
        try:
            length = int(str(row[controls['length_column']]).replace(',', ''))
        except (ValueError, KeyError):
            raise Unresolved('scaffold_length_required', 'Gene Cart omitted official full scaffold length') from None
        if not scaffold or any(c.isspace() for c in scaffold) or length <= 0:
            raise Unresolved('gene_cart_mapping_unrecognized', 'Gene Cart scaffold identifier/length is invalid')
        result.append(dict(taxon=key[0], gene=key[1], scaffold=scaffold, length=length,
            url=safe_url(url), evidence=dict(method='IMG_GeneCart_batch_native_gene_scaffold_columns',
                                           source=safe_url(url))))
        seen.add(key if key in wanted else (None, key[1]))
        original = str(row[controls['gene_column']])
        if original not in previous:
            added.add(original)
    return result, sorted(wanted - seen, key=lambda x: (x[0] or '', x[1])), added
