"""Strict parsing of official NCBI protein records and single-query IPG groups."""

import csv
import io
import re
import xml.etree.ElementTree as ET

def ipg_rows(text):
    reader = csv.DictReader(io.StringIO(text), delimiter='\t')
    required = {'Id', 'Protein', 'Nucleotide Accession'}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError('Unexpected IPG schema: ' + text[:160])
    # IPG uses N/A for proteins whose current report has no nucleotide location.
    return [row for row in reader if re.fullmatch(r'[A-Z][A-Z_]*\d+(?:\.\d+)?',
                                                 row.get('Nucleotide Accession','').strip())]


def single_ipg_links(text):
    """A single requested accession selects its official identical-protein group.

    Its historical WP accession may not appear in any current annotation row.
    Multiple groups are rejected rather than guessing which rows belong to it.
    """
    rows = ipg_rows(text)
    groups = {row['Id'] for row in rows}
    if len(groups) > 1:
        raise ValueError('Single-accession IPG response contains multiple groups')
    return rows


def validate_protein(text, accession, expected):
    root = ET.fromstring(text)
    records = [x for x in root.findall('.//GBSeq')
               if x.findtext('GBSeq_accession-version') == accession]
    if len(records) != 1:
        raise ValueError('Requested protein version unavailable: ' + accession)
    actual = records[0].findtext('GBSeq_sequence','').upper().rstrip('*')
    if not actual or actual != expected.upper().rstrip('*'):
        raise ValueError('Protein sequence mismatch: ' + accession)
    return records[0].findtext('GBSeq_comment','')



def elink_rows(text):
    root=ET.fromstring(text)
    if root.findall('.//ERROR'):
        raise ValueError('NCBI ELink returned an error')
    if not root.findall('LinkSet'):
        raise ValueError('Missing ELink LinkSet')
    links={}
    for group in root.findall('.//LinkSetDb'):
        if group.findtext('DbTo')!='nuccore':continue
        name=group.findtext('LinkName','')
        if name not in {'protein_nuccore','protein_nuccore_wp','protein_nuccore_mrna'}:continue
        for row in group.findall('Link'):
            uid=row.findtext('Id')
            if uid and uid.isdigit():links.setdefault(uid,[]).append(name)
    return links
