"""Update both frozen day exports with verified JGI projects, not unverified DNA."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--evidence', type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    evidence = json.loads(args.evidence.read_text())
    projects = {r['protein_id']: r for r in evidence['relationships']}
    for day in config['days']:
        mapping = Path(day['mapping'])
        output = mapping.parent
        with mapping.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            fields = reader.fieldnames
            rows = list(reader)
        affected = []
        for row in rows:
            project = projects.get(row['protein_id'])
            if project is None or day['name'] not in project['days']:
                continue
            if row['nucleotide_id']:
                raise ValueError('Refusing to replace an existing nucleotide relationship')
            assert not project['contig_verified']
            row['reason'] = (
                'JGI_project_identified:' + project['jgi_project_id'] +
                '; original_metatranscriptome_assembly_PURGED'
                '; Data_Portal_authentication_HTTP_401'
                '; restoration_not_submitted; exact_contig_not_yet_verified')
            column = 'mapping_evidence' if 'mapping_evidence' in row else 'evidence_json'
            details = json.loads(row[column] or '{}')
            details['metaclust_jgi_project_followup'] = project
            details['followup_receipt'] = str(args.evidence)
            row[column] = json.dumps(details, sort_keys=True)
            affected.append(row['protein_id'])
        unresolved = [r for r in rows if not r['nucleotide_id']]
        subsets = [('protein_to_nucleotide.tsv', rows), ('unresolved.tsv', unresolved)]
        if (output/'mapping_unresolved.tsv').exists():
            subsets.append(('mapping_unresolved.tsv', unresolved))
        for name, subset in subsets:
            path = output/name
            temporary = path.with_suffix(path.suffix+'.partial')
            with temporary.open('w') as handle:
                writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
                writer.writeheader()
                writer.writerows(subset)
            temporary.replace(path)
        receipt = json.loads((output/'completion.json').read_text())
        receipt['metaclust_project_followup'] = dict(
            evidence=str(args.evidence), proteins_with_verified_project=affected,
            additional_nucleotides_retrieved=0, exact_contigs_verified=0,
            blocker='Data Portal HTTP 401; source assembly PURGED; restoration not submitted')
        for name, _ in subsets:
            path = output/name
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if 'outputs' in receipt and name in receipt['outputs']:
                receipt['outputs'][name] = dict(bytes=path.stat().st_size, sha256=digest)
            if 'output_sha256' in receipt:
                receipt['output_sha256'][name] = digest
        (output/'completion.json').write_text(json.dumps(receipt, indent=2)+'\n')
        print(day['name'], 'project identifications updated:', len(affected),
              'additional nucleotide records: 0')


if __name__ == '__main__':
    main()
