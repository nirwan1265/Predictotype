"""Export ten trait/population candidate tables from reviewed frozen results."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'docs/results/maize_new_target_traits'
REVIEW = BASE / 'shared_candidate_review'
OUT = ROOT / 'manuscript/tables/maize_candidates'
TRAITS = {'GY': 'Grain yield', 'SY': 'Stover yield', 'SACC': 'Saccharification',
          'Zn': 'Grain zinc', 'Fe': 'Grain iron'}


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def main():
    OUT.mkdir(exist_ok=True)
    annotations = read(REVIEW / 'panther_all_candidates.csv')
    shared = {(r['trait'], r['gene_id']) for r in read(REVIEW / 'shared_batch_candidates.csv')}
    literature = read(REVIEW / 'literature_evidence.csv')
    overlaps = {r['trait']: r for r in read(BASE / 'gene_overlap_summary.csv')}
    index = ['# Candidate gene tables by trait and target population', '',
             'All tables use the strict full-batch Bonferroni threshold over 13,295,475',
             'requested tests. One row represents one AGPv4 candidate gene; v5 mappings',
             'retain ambiguity. Coordinates remain AGPv4. Raw p-values and distances',
             'come from the archived association tables. PANTHER annotations are labeled',
             'with their matched v5 IDs. Blank annotations are retained.', '',
             '| Trait | NAM | Landraces | Shared v4 genes |', '|---|---|---|---:|']
    total = 0
    for trait, name in TRAITS.items():
        counts = []
        for pop in ('nam', 'landrace'):
            originals = read(BASE / trait / pop / 'gwas/v5_batch/predicted_primary_candidate_genes_with_v5.csv')
            rows = []
            for original in originals:
                matches = [a for a in annotations if a['trait'] == trait and a['population'] == pop
                           and a['gene_id_v4'] == original['gene_id']]
                evidence = [e for e in literature if e['gene_id_v4'] == original['gene_id']
                            and trait in e['traits'].split(';')]
                row = dict(trait=trait, population=pop, **original)
                row['shared_in_both_populations'] = (trait, original['gene_id']) in shared
                for key in ('description', 'panther_family', 'protein_class', 'molecular_function',
                            'biological_process', 'cellular_component', 'match_type'):
                    row['panther_' + key] = ' || '.join(a['lookup_gene_v5'] + ': ' + a[key]
                                                     for a in matches if a[key])
                row['literature_name'] = ';'.join(e['review_name'] for e in evidence)
                row['literature_evidence_tier'] = ';'.join(e['evidence_tier'] for e in evidence)
                row['literature_urls'] = ';'.join(e['literature_urls'] for e in evidence)
                row['literature_limitation'] = ' || '.join(e['limitation'] for e in evidence)
                row['external_v5_suggestion'] = ';'.join(e['external_v5_suggestion'] for e in evidence
                                                        if e['external_v5_suggestion'])
                rows.append(row)
            assert len(rows) == len({r['gene_id'] for r in rows})
            counts.append(len(rows))
            with (OUT / f'{trait}_{pop}_candidates.csv').open('w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
                w.writeheader(); w.writerows(rows)
            total += len(rows)
        index.append(f'| {name} | [{counts[0]} genes]({trait}_nam_candidates.csv) | '
                     f'[{counts[1]} genes]({trait}_landrace_candidates.csv) | '
                     f'{overlaps[trait]["shared_batch_genes"]} |')
    index += ['', 'These are candidates near genotype-derived score associations, not validated',
              'causal genes. There are no measured target labels for these five traits.',
              'Shared genes need not have the same significant SNP or model in both populations.',
              'See the repository literature review for the focused biological interpretation.', '',
              'Regenerate with `python scripts/export_maize_candidate_tables.py`.']
    (OUT / 'README.md').write_text('\n'.join(index) + '\n')
    counts_tex = []
    for trait, name in TRAITS.items():
        r = overlaps[trait]
        counts_tex.append(f'{name} & {r["nam_batch_genes"]} & {r["landrace_batch_genes"]} & {r["shared_batch_genes"]} \\\\')
    (OUT / 'counts.tex').write_text(
        '\\begin{tabular}{lrrr}\n\\toprule Trait & NAM & Landraces & Shared\\\\\\midrule\n'
        + '\n'.join(counts_tex) + '\n\\bottomrule\n\\end{tabular}\n')
    print(json.dumps(dict(tables=10, candidate_rows=total, shared_trait_gene_rows=151)))


if __name__ == '__main__':
    main()
