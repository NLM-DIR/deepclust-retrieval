"""Validate full-scaffold DNA exports and explicit missing-file responses."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
import io
from scripts.deepclust.providers.img.img_scaffold_web import Page
from scripts.deepclust.common.nucleotide_common import Unresolved,fasta_records,validate_nucleotide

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
