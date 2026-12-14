"""Join a user-supplied PANTHER export to archived maize candidate tables.

Keyword flags support manual review; they are not enrichment results or
evidence of a trait effect. No prediction or association analyses are run.
"""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1] / 'docs/results/maize_new_target_traits/shared_candidate_review'
FIELDS = ['query_gene', 'display_gene', 'description', 'panther_family',
          'protein_class', 'molecular_function', 'biological_process', 'cellular_component']


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (BASE / name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panther_export', type=Path)
    args = parser.parse_args()
    annotations = []
    with args.panther_export.open(newline='') as f:
        for values in csv.reader(f, delimiter='\t'):
            if not values or not values[0].strip():
                continue
            match = re.search(r'EnsemblGenome=([^|]+)', values[0])
            if not match:
                raise ValueError('Unrecognized PANTHER row: ' + values[0])
            values += [''] * max(0, 8 - len(values))
            annotations.append(dict(zip(FIELDS, [match[1]] + values[1:8])))
    lookup = {r['query_gene']: (r, 'query_id') for r in annotations}
    assert len(lookup) == len(annotations), 'Duplicate query IDs need explicit review'
    # Some PANTHER rows explicitly group more than one submitted gene ID.
    for r in annotations:
        for gene in r['display_gene'].split(','):
            lookup.setdefault(gene.strip(), (r, 'grouped_display_id'))
    shared = {(r['trait'], r['gene_id']) for r in read(BASE / 'shared_batch_candidates.csv')}
    patterns = {
        'metal_homeostasis': r'iron ion transmembrane|zinc ion transmembrane|metal ion transport|'
                            r'brutus|nicotianamine|ferritin|metal tolerance|heavy metal|'
                            r'metal transporter|zinc transporter|iron transport|yellow stripe',
        'cell_wall': r'cellulose|lignin|xyloglucan|xylan|pectin|phenylalanine ammonia|'
                     r'cinnam|laccase|feruloyl|cell wall|cytochrome p450 98',
        'carbon_seed_growth': r'big grain|sucrose|starch|sugar transport|pyruvate kinase|'
                              r'grain filling|seed development|auxin|gibberellin',
    }
    joined = []
    for candidate in read(BASE / 'GO_lookup/all_candidates.csv'):
        for gene in filter(None, candidate['gene_ids_v5'].split(';')):
            annotation, match_type = lookup.get(gene, (dict.fromkeys(FIELDS, ''), 'missing'))
            text = ' '.join(annotation.values()).lower()
            flags = ';'.join(label for label, regex in patterns.items() if re.search(regex, text))
            joined.append(dict(candidate, lookup_gene_v5=gene,
                               shared_in_both=(candidate['trait'], candidate['gene_id_v4']) in shared,
                               annotation_found=match_type != 'missing', match_type=match_type,
                               screen_flags=flags, **annotation))
    write('panther_annotations.csv', annotations)
    write('panther_all_candidates.csv', joined)
    write('panther_flagged_candidates.csv', [r for r in joined if r['screen_flags']])
    summary = dict(source_filename=args.panther_export.name,
                   source_sha256=hashlib.sha256(args.panther_export.read_bytes()).hexdigest(),
                   annotation_rows=len(annotations),
                   missing_v5=sorted({r['lookup_gene_v5'] for r in joined if not r['annotation_found']}),
                   grouped_display_rows=[r for r in annotations if r['query_gene'] != r['display_gene']],
                   note='Export supplies no per-term evidence codes; functions may be inferred. Flags are manual-screening aids, not enrichment or validation.')
    (BASE / 'panther_join_provenance.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
