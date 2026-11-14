"""Select CDS annotations and matching full assemblies before considering readiness."""

from pathlib import Path


def plain_name(file):
    name = Path(file['file_name']).name.lower()
    return name[:-3] if name.endswith('.gz') else name


def annotation_family(file):
    name = plain_name(file)
    if not name.endswith('.gff') or 'unassembled' in name:
        return None
    for suffix in ('_functional_annotation.gff', '_structural_annotation.gff', '.assembled.gff'):
        if name.endswith(suffix):
            return name[:-len(suffix)], 'assembled' if suffix.startswith('.') else 'imgap'
    # Feature-specific or caller-specific tracks are not complete CDS annotations.
    excluded = ('rfam', 'rrna', 'ncrna', 'trna', 'tmrna', 'pfam', 'tigrfam',
                'cath', 'cog', 'supfam', 'smart', '_ko_ec', '_crt', 'prodigal', 'genemark')
    if any(word in name for word in excluded):
        return None
    return name[:-4], 'generic'


def compatible_pair(gff, nucleotide):
    family = annotation_family(gff)
    if family is None:
        return False
    prefix, kind = family
    name = plain_name(nucleotide)
    if kind == 'assembled':
        return name == prefix + '.assembled.fna'
    if kind == 'imgap':
        return name == prefix + '_contigs.fna'
    return name in (prefix + '.fna', prefix + '.fasta')


def availability(file):
    return (file.get('file_status') != 'RESTORED',
            int(file.get('bytes', file.get('file_size', 0)) or 0),
            file.get('file_id', file.get('_id', '')))


def select_project_files(candidates):
    """Require a semantically compatible pair or complete project bundle.

    Input rows carry role, file_name, file_status and bytes/file_size. All original
    rows are returned unchanged. Raw contigs need an explicit official crosswalk;
    this selector never invents a renaming rule.
    """
    bundles = [f for f in candidates if f['role'] == 'bundle']
    pairs = [(g, n) for g in candidates if g['role'] == 'gff'
             for n in candidates if n['role'] == 'nucleotide' and compatible_pair(g, n)]
    def pair_key(pair):
        g, n = pair
        name = plain_name(g)
        return (sum(f.get('file_status') != 'RESTORED' for f in pair),
                not name.endswith(('_functional_annotation.gff', '.assembled.gff')),
                sum(availability(f)[1] for f in pair), name, plain_name(n))
    ready_bundles = [f for f in bundles if f.get('file_status') == 'RESTORED']
    if ready_bundles:
        return [min(ready_bundles, key=availability)]
    ready_pairs = [p for p in pairs if all(f.get('file_status') == 'RESTORED' for f in p)]
    if ready_pairs:
        return list(min(ready_pairs, key=pair_key))
    if bundles:
        return [min(bundles, key=availability)]
    if pairs:
        return list(min(pairs, key=pair_key))
    raise ValueError('No compatible full CDS annotation/assembly pair or complete project bundle')
