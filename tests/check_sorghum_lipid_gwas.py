"""Synthetic true-ratio, reciprocal uniqueness and shared genotype-QC checks."""
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from sorghum_lipid_gwas import outcome_catalog,log_intensity,target_qc

classes=[f'C{i:02d}' for i in range(17)];catalog=outcome_catalog(classes)
assert len(catalog)==153
ratios=[r for r in catalog if r['kind']=='ratio'];assert len(ratios)==136
pairs={(r['numerator'],r['denominator']) for r in ratios}
assert all((b,a) not in pairs for a,b in pairs) and len(pairs)==136
a=log_intensity([np.log10(11)])[0];b=log_intensity([np.log10(6)])[0]
np.testing.assert_allclose(a-b,np.log10(2),atol=1e-14)
assert abs((np.log10(11)-np.log10(6))-np.log10(2))>.01
np.testing.assert_allclose(log_intensity([1000]),[1000])
assert np.isfinite(log_intensity([1e-12])).all()
for invalid in ([0],[-1],[np.nan]):
    try:log_intensity(invalid)
    except ValueError:pass
    else:raise AssertionError('Nonpositive or invalid predicted intensity accepted')
G=np.array([[0,2]*10,[0]*20,[0,2]*10,[0,2]*10],dtype=np.float32)
G[2,0]=np.nan;G[3,:2]=np.nan
keep,means,freq,missing=target_qc(G)
np.testing.assert_equal(keep,[True,False,True,False])
print('136 unique one-direction ratios, exact inverse-pseudocount scale, numerical stability and genotype QC passed; synthetic inputs only.')
