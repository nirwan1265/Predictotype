from pathlib import Path
import os
import sys
import numpy as np
import pandas as pd

root = Path.cwd()
task = int(sys.argv[1])
base = root.parent/'transfer_compare'
scratch = Path(os.environ['GWAS_TMP'])
index = pd.read_csv('transfers.csv').set_index('task').index.get_loc(task)
pred = pd.read_csv(root/'results/transfer'/f'{index}.csv',dtype={'id':str},
                   float_precision='round_trip').set_index('id')
assert pred.index.is_unique
if task < 234:
    import expand_fit as ex
    job = pd.read_csv(base/'cache/plan.csv').iloc[task]
    src,dst,trait,hold = job[['source','target','trait','hold']]
    shared = root.parent/'within17/cache'
    if src=='RDP1':
        lab,markers,g = ex.load(shared/src)
        groups = pd.read_csv(base/'cache/groups.csv',dtype=str).set_index('sample').group.loc[lab.index]
        ids = lab.index[groups.eq(hold)]
    elif src in ['Ames','Goodman']:
        lab,markers,g = ex.load(shared/dst)
        ids = lab.index
    else:
        lab,markers,g = ex.load(base/'cache'/('AT_'+trait))
        ids = lab.index[lab.role.eq('source_train' if src=='AtPoly' else 'target_test')]
    ids = ids[lab.loc[ids,trait].astype(float).notna()]
    assert set(ids)==set(pred.index)
    pred = pred.loc[ids]
    measured = lab.loc[ids,trait].astype(float)
    np.testing.assert_allclose(pred.measured,measured)
    pred['measured'] = measured
    if 'marker' not in markers:
        markers['marker']=markers.chromosome.astype(str)+':'+markers.position.astype(str)
    markers.to_csv(scratch/'map.csv',index=False)
    g[lab.index.get_indexer(ids)].astype('<f4').tofile(scratch/'target.bin')
for model in ['WeightedGBLUP','FixedSnpGBLUP']:
    assert np.isfinite(pred[model]).all() and pred[model].std()>0
pred.to_csv(scratch/'score.csv',index_label='sample')
