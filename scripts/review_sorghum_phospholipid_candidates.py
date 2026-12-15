"""Export trait-specific support for a manually reviewed phospholipid shortlist.

Reads completed primary GWAS annotations; never fits models or reruns GWAS.
Ratios with a constant component are exported separately from the main evidence.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'result/sorghum_lipid_gwas'
OUT = BASE / 'trait_specific_review'
REVIEW = {
    'SORBI_3009G014600': 'Priority: PLA1 annotation; CTL PC and LPC/PC support. Substrate specificity unvalidated in sorghum.',
    'SORBI_3001G008600': 'Priority: NPC4-related family; LIN PC and DG/PC support. Family assignment, not validated NPC4 orthology.',
    'SORBI_3003G269800': 'Exploratory: CRAL-TRIO lipid-binding domain; LIN PC, PE and PC/PE support. No demonstrated PC-to-PE conversion.',
    'SORBI_3006G214500': 'Supporting: LCAT-like 4; LIN FA, TG and FA/PC support. Arabidopsis LCAT4 prefers sn-2 hydrolysis; do not label PLA1.',
    'SORBI_3001G320200': 'Supporting: PLD beta1-family; LIN FA and FA/PC support, not a direct PC/PA association.',
    'SORBI_3007G194800': 'Supporting: TAG lipase-family; LIN PC, PS and DG/PC support. Not a demonstrated PC-specific lipase.',
    'SORBI_3005G017200': 'Pathway context: PE synthesis enzyme annotation, but associated traits are CTL DG and galactolipids, not PE or PC/PE.',
    'SORBI_3010G261500': 'Pathway context: LPCAT family annotation, but supported traits are LIN DG/MG/galactolipid ratios, not LPC/PC.',
    'SORBI_3005G111400': 'Pathway context: chloroplastic PLA1 family; ratio-only support, not PC or LPC/PC.',
}


def main():
    OUT.mkdir(exist_ok=True)
    with (BASE / 'go_recurrence/gene_recurrence_ranked_by_shared_sums.csv').open() as f:
        annotations = {r['gene_id']: r for r in csv.DictReader(f)}
    with (BASE / 'go_annotation_inputs/gene_trait_model_mapping.csv').open() as f:
        source = [r for r in csv.DictReader(f) if r['gene_id'] in REVIEW]
    fields = list(source[0]) + ['GeneName', 'Famliy_SubFamily', 'GO_MF', 'GO_BP', 'GO_CC', 'review_note']
    for name, accepted in [('candidate_trait_model_support.csv', True), ('constant_component_ratio_support.csv', False)]:
        with (OUT / name).open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
            writer.writeheader()
            for r in source:
                valid = r['kind'] == 'sum' or r['both_components_variable'] == 'True'
                if valid != accepted:
                    continue
                a = annotations[r['gene_id']]
                writer.writerow({**r, **{k: a[k] for k in fields if k in a and k != 'gene_id'}, 'review_note': REVIEW[r['gene_id']]})
    print(f'Saved {len(REVIEW)} reviewed genes to {OUT}')


if __name__ == '__main__':
    main()
