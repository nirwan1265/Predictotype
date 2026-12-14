"""Check the archived completed batch and export compact numerical summaries.

No model fitting, GWAS reruns or functional gene assignments are performed.
"""
import csv
import json
import math
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'docs/results/maize_new_target_traits'
INPUT=ROOT/'docs/results/maize_new_target_traits_inputs'


def read(path,delimiter=','):
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))


def write(name,rows,columns=None):
    with (BASE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=columns or list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)


def candidate_ids(trait,target,batch=False):
    folder='v5_batch' if batch else 'v5'
    path=BASE/trait/target/'gwas'/folder/'predicted_primary_candidate_genes_with_v5.csv'
    rows=read(path)
    ids={r['gene_id'] for r in rows}
    assert len(ids)==len(rows)
    return ids


def main():
    catalog=read(INPUT/'traits.csv')
    labels={r['trait']:r for r in catalog}
    scans=read(BASE/'association_summary.csv')
    evaluations=read(BASE/'evaluation_summary.csv')
    jobs=read(BASE/'job_accounting.psv',delimiter='|')
    assert len(jobs)==376 and all(j['State']=='COMPLETED' and j['ExitCode']=='0:0' for j in jobs)
    assert len(scans)==306 and len(evaluations)==306
    assert len({(r['trait'],r['target'],r['model']) for r in scans})==306
    assert Counter(r['status'] for r in scans)=={'ok':304,'skipped_degenerate_outcome':2}
    for r in scans:
        assert int(r['batch_hits'])<=int(r['primary_hits'])<=int(r['within_scan_bonferroni'])
    for r in evaluations:
        known=r['target']=='nam' and r['trait'] in ('PH','EH','DTS','ASI')
        assert int(r['n'])==(3847 if known else 0)
        if not known:assert all(r[k]=='NA' for k in ('correlation','rmse','mae','bias'))
    winners=[]
    for trait in ('PH','EH','DTS','ASI'):
        rows=[r for r in evaluations if r['trait']==trait and r['target']=='nam']
        best=max(rows,key=lambda r:float(r['correlation']))
        error=min(rows,key=lambda r:float(r['rmse']))
        winners.append(dict(trait=trait,label=labels[trait]['label'],n=best['n'],
            highest_correlation_model=best['model'],correlation=best['correlation'],
            correlation_winner_rmse=best['rmse'],correlation_winner_bias=best['bias'],
            lowest_rmse_model=error['model'],lowest_rmse=error['rmse'],units=labels[trait]['units']))
    write('nam_measured_trait_summary.csv',winners)
    panel_summary=[];overlap=[]
    for trait in labels:
        primary={pop:candidate_ids(trait,pop) for pop in ('nam','landrace')}
        strict={pop:candidate_ids(trait,pop,True) for pop in ('nam','landrace')}
        for pop in primary:assert strict[pop]<=primary[pop]
        overlap.append(dict(trait=trait,nam_primary_genes=len(primary['nam']),
            landrace_primary_genes=len(primary['landrace']),
            shared_primary_genes=len(primary['nam']&primary['landrace']),
            nam_batch_genes=len(strict['nam']),landrace_batch_genes=len(strict['landrace']),
            shared_batch_genes=len(strict['nam']&strict['landrace'])))
        for target in ('nam','landrace'):
            wide=read(BASE/trait/target/'predictions_wide.csv')
            expected_n=3847 if target=='nam' else 3539
            assert len(wide)==expected_n and len({r['sample'] for r in wide})==expected_n
            predicted_columns={k for k in wide[0] if k.startswith('predicted.')}
            assert len(predicted_columns)==9
            assert all(math.isfinite(float(r[c])) for r in wide for c in predicted_columns)
            rows=[r for r in scans if r['trait']==trait and r['target']==target]
            assert len(rows)==9
            tested={r['n_snps'] for r in rows};assert len(tested)==1
            # Associated tests across models, plus a separate unique-marker union.
            pairs=set();markers=set()
            path=BASE/trait/target/'gwas/v5/predicted_primary_snp_genes_with_v5.csv'
            for r in read(path):
                assert float(r['p_primary'])<.05
                pairs.add((r['model'],r['marker']));markers.add(r['marker'])
            expected=sum(int(r['primary_hits']) for r in rows)
            assert len(pairs)==expected
            panel_summary.append(dict(trait=trait,label=labels[trait]['label'],target=target,
                n_train=labels[trait]['n_train'],n_targets=3847 if target=='nam' else 3539,
                scan_markers=next(iter(tested)),successful_scans=sum(r['status']=='ok' for r in rows),
                skipped_scans=sum(r['status']!='ok' for r in rows),
                primary_model_snp_tests=expected,primary_distinct_snps=len(markers),
                batch_model_snp_tests=sum(int(r['batch_hits']) for r in rows),
                primary_candidate_genes=len(primary[target]),batch_candidate_genes=len(strict[target])))
    write('trait_population_summary.csv',panel_summary)
    write('gene_overlap_summary.csv',overlap)
    summary=dict(slurm_tasks=376,completed_fits=306,successful_score_scans=304,
        constant_outcome_skips=2,annotated_experiments=34,
        batch_marker_tests=json.loads((BASE/'batch_correction.json').read_text())['total_requested_marker_tests'],
        limitations=['Unknown target traits have no accuracy estimates',
          'Gene-window overlaps are not independent loci or functional validation',
          'Full-batch correction supplements per-trait correction',
          'Weak landrace imputation and original phenotype estimation remain limitations'])
    (BASE/'verified_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
