"""Export shared candidate evidence without rerunning models or GWAS.

The input symbol snapshot and literature review are deliberately separate from
the original association annotations. External ID updates never replace the
frozen v4-to-v5 cross-reference used in those annotations.
"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'docs/results/maize_new_target_traits'
REVIEW = BASE / 'shared_candidate_review'
TRAITS = ('GY', 'SY', 'SACC', 'Zn', 'Fe')


def read(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def write(name, rows):
    with (REVIEW / name).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    symbols = read(REVIEW / 'selected_symbol_snapshot.csv')
    evidence = read(REVIEW / 'literature_evidence.csv')
    shared = []
    for trait in TRAITS:
        tables = {}
        for pop in ('nam', 'landrace'):
            path = BASE / trait / pop / 'gwas/v5_batch/predicted_primary_candidate_genes_with_v5.csv'
            records = read(path)
            tables[pop] = {row['gene_id']: row for row in records}
            assert len(records) == len(tables[pop])
        for gene in sorted(tables['nam'].keys() & tables['landrace'].keys()):
            a, b = (tables[p][gene] for p in ('nam', 'landrace'))
            assert all(a[k] == b[k] for k in
                       ('gene_id_v5', 'chromosome', 'gene_start', 'gene_end', 'coordinate_build'))
            names = [r for r in symbols if r['matched_candidate_v4'] == gene]
            hits = [r for r in evidence if r['gene_id_v4'] == gene and trait in r['traits'].split(';')]
            row = {k: a[k] for k in ('gene_id', 'gene_id_v5', 'v5_mapping_status',
                                     'coordinate_build', 'chromosome', 'gene_start', 'gene_end')}
            row.update(symbols=';'.join(sorted({r['symbol'] for r in names if r['symbol']})),
                       symbol_names=';'.join(sorted({r['full_name'] for r in names if r['full_name']})),
                       trait=trait)
            for pop, table in tables.items():
                for key in ('models', 'markers', 'min_p_value', 'min_distance_bp'):
                    row[pop + '_' + key] = table[gene][key]
            row.update(shared_markers=';'.join(sorted(set(a['markers'].split(';')) &
                                                       set(b['markers'].split(';')))),
                       literature_reviewed=bool(hits),
                       evidence_tier=';'.join(r['evidence_tier'] for r in hits),
                       external_v5_suggestion=';'.join(r['external_v5_suggestion'] for r in hits
                                                     if r['external_v5_suggestion']))
            shared.append(row)
    expected = {'GY': 43, 'SY': 32, 'SACC': 9, 'Zn': 41, 'Fe': 26}
    assert {t: sum(r['trait'] == t for r in shared) for t in TRAITS} == expected
    assert all(any(r['gene_id'] == e['gene_id_v4'] and r['trait'] in e['traits'].split(';')
                   for r in shared) for e in evidence)
    write('shared_batch_candidates.csv', shared)
    write('literature_shortlist_with_associations.csv',
          [dict(r, **{k: e[k] for k in ('review_name', 'evidence_summary', 'limitation',
                                        'annotation_url', 'literature_urls')})
           for r in shared for e in evidence
           if r['gene_id'] == e['gene_id_v4'] and r['trait'] in e['traits'].split(';')])
    print(json.dumps(dict(trait_gene_rows=len(shared), unique_v4_genes=len({r['gene_id'] for r in shared}),
                          counts=expected, literature_reviewed_rows=sum(r['literature_reviewed'] for r in shared)),
                     indent=2))


if __name__ == '__main__':
    main()
