from pathlib import Path
import sys
import numpy as np
import pandas as pd
import torch
from lightgbm import LGBMRegressor
from within_fit import rr
from frozen_fit import fit_weighted

pair, trait, source = sys.argv[1:]
source = int(source)
root = Path('data') / pair
out = Path('results') / pair / f'{trait}_{source}'
out.mkdir(parents=True, exist_ok=True)
markers = pd.read_csv(root/'map.csv')
g = np.fromfile(root/'genotypes.bin', np.int8).reshape(-1, len(markers))
groups = np.split(np.arange(len(g)), 2)
a, b = groups[source], groups[1-source]
y = torch.tensor(pd.read_csv(root/f'{trait}_phenotype.csv').y.to_numpy()[a], dtype=torch.float32)
x, target = (torch.tensor(g[i], dtype=torch.float32) for i in (a,b))
torch.set_num_threads(1)
loc = markers.chromosome.to_numpy(), markers.position.to_numpy()
for name, share in [('Predictotype', None), ('NoMajor', 0.)]:
    dest = out/name
    dest.mkdir(exist_ok=True)
    fit_weighted(x,y,loc,lambda: target,(b+1).tolist(),dest, fixed_share=share)
sd = x.std(0)
keep = sd > 1e-6
X = (x[:,keep]-x.mean(0)[keep])/sd[keep]
T = (target[:,keep]-x.mean(0)[keep])/sd[keep]
boost = LGBMRegressor(n_estimators=100,learning_rate=.1,num_leaves=31,n_jobs=1,random_state=480,
                     verbosity=-1,force_col_wise=True,deterministic=True)
boost.fit(X.numpy(),((y-y.mean())/y.std()).numpy())
pred = pd.DataFrame({'id':b+1})
for name in ['Predictotype','NoMajor']:
    fit = pd.read_csv(out/name/'M16.csv')
    assert np.array_equal(pred.id,fit.id)
    pred[name] = fit.M16
pred['LightGBM'] = y.mean().item()+y.std().item()*boost.booster_.predict(T.numpy(),num_threads=1)
pred['rrBLUP'] = np.asarray(rr(x-x.mean(0), target-x.mean(0), y-y.mean())).ravel()+y.mean().item()
assert np.isfinite(pred.to_numpy()).all()
pred.to_csv(out/'predictions.csv',index=False)
