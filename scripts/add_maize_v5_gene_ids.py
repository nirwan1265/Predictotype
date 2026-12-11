"""Add MaizeGDB v5 cross-references to existing gene CSVs; retain v4 coordinates."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path


def run(annotation, mapping, output):
    lookup = {}
    with mapping.open(newline='') as f:
        for row in csv.reader(f, delimiter='\t'):
            if len(row) != 2 or not re.fullmatch(r'Zm00001d\d+', row[0]):
                raise ValueError(f'Unexpected mapping row: {row}')
            targets = [x.strip() for x in row[1].split(',') if x.strip()]
            if any(not re.fullmatch(r'Zm00001eb\d+', x) for x in targets):
                raise ValueError(f'Unexpected v5 IDs: {row}')
            lookup.setdefault(row[0], set()).update(targets)
    output.mkdir(parents=True, exist_ok=True)
    reports = {}
    files = sorted(annotation.glob('*candidate_genes.csv')) + sorted(annotation.glob('*snp_genes.csv'))
    if not files:
        raise ValueError('No gene tables found')
    for path in files:
        with path.open(newline='') as f:
            reader = csv.DictReader(f)
            fields = reader.fieldnames
            rows = list(reader)
        assert 'gene_id' in fields
        counts = Counter()
        for row in rows:
            gene = row['gene_id']
            targets = sorted(lookup.get(gene, set()))
            status = ('no_candidate_gene' if not gene else 'not_in_mapping' if gene not in lookup
                      else 'no_v5_counterpart' if not targets else 'multiple_matches' if len(targets)>1
                      else 'single_match')
            row.update(gene_id_v5=';'.join(targets), v5_mapping_status=status,
                       v5_match_count=len(targets), coordinate_build='AGPv4')
            counts[status] += 1
        new_fields = fields[:fields.index('gene_id')+1] + ['gene_id_v5','v5_mapping_status','v5_match_count','coordinate_build'] + fields[fields.index('gene_id')+1:]
        target = output / path.name.replace('.csv', '_with_v5.csv')
        with target.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=new_fields, lineterminator="\n")
            w.writeheader(); w.writerows(rows)
        with target.open(newline='') as f:
            saved = list(csv.DictReader(f))
        assert len(saved) == len(rows)
        for before, after in zip(rows, saved):
            assert all(before[k] == after[k] for k in fields)
        reports[path.name] = dict(rows=len(rows), statuses=dict(counts),
                                 source_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (output / 'v5_mapping_provenance.json').write_text(json.dumps(dict(
        mapping_file=str(mapping.resolve()), mapping_sha256=hashlib.sha256(mapping.read_bytes()).hexdigest(),
        mapping_source_url='https://download.maizegdb.org/Pan-genes/B73_gene_xref/B73v4_to_B73v5.tsv',
        original_annotation_directory=str(annotation.resolve()), tables=reports,
        note='Gene cross-references only, not coordinate liftover. Multiple matches retained. Original fields unchanged.'), indent=2)+'\n')
    print(json.dumps(reports, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--annotation', type=Path, required=True)
    p.add_argument('--mapping', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    run(a.annotation.expanduser(), a.mapping.expanduser(), a.output.expanduser())
