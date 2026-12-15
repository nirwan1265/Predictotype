"""Ratio direction and constant-component interpretation checks; no analyses."""
import csv
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import review_sorghum_lipid_gwas as p

catalog=p.catalog();assert len(catalog)==len({r['original_outcome'] for r in catalog})==12
original={r['outcome'] for r in p.rows(Path(__file__).resolve().parents[1]/'result/sorghum_lipid_gwas/gwas/outcomes.csv')}
for r in catalog:
    assert r['original_outcome'] in original
    a,b=r['numerator'],r['denominator'];first,second=sorted((a,b));logintensity={a:4.,b:2.}
    assert (logintensity[first]-logintensity[second])*r['display_effect_sign']==2

def total(cls,status):
    return dict(condition='LIN',model='lasso',kind='sum',numerator=cls,status=status,sd_input='0' if status!='ok' else '1')
scans=[total('PC','ok'),total('PE','ok'),total('LPC','skipped_constant'),
       dict(condition='LIN',model='lasso',kind='ratio',outcome='ratio_LPC__PC'),
       dict(condition='LIN',model='lasso',kind='ratio',outcome='ratio_PC__PE')]
p.component_flags(scans)
assert scans[-2]['both_components_variable'] is False
assert scans[-2]['numerator_sum_status']=='ok'  # requested PC/LPC; original scan is LPC/PC
assert scans[-2]['denominator_sum_status']=='skipped_constant'
assert scans[-1]['both_components_variable'] is True
print('All pathway ratios exist without reverse duplicates; effect direction and constant-denominator flags passed.')
