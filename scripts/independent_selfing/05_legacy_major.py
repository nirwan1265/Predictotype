"""Fit the archived M1-LD-Major specification to an existing transfer."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import torch
from within_fit import fit, FIXED

pair, trait, direction = sys.argv[1:]
root = Path('data') / pair
out = Path('results') / pair / f'{trait}_{direction}'
markers = pd.read_csv(root/'map.csv')
g = np.fromfile(root/'genotypes.bin', np.int8).reshape(-1, len(markers))
groups = np.split(np.arange(len(g)), 2)
a, b = groups[int(direction)], groups[1-int(direction)]
y = pd.read_csv(root/f'{trait}_phenotype.csv').y.to_numpy()[a]
x, target, response = [torch.as_tensor(z, dtype=torch.float32) for z in (g[a],g[b],y)]
torch.set_num_threads(1)
loc = markers.chromosome.to_numpy(), markers.position.to_numpy()
pred, _ = fit(x,response,target,loc,470,[FIXED['Combined']])
assert np.isfinite(pred[:,-1]).all()
pd.DataFrame({'id':b+1,'M1_LD_Major':pred[:,-1]}).to_csv(out/'legacy_major.csv',index=False)
