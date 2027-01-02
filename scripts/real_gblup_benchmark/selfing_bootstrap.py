"""Pair bootstrap conditional on the original calibration split and estimated cutoffs."""
from pathlib import Path
import numpy as np
import pandas as pd

fdr = pd.read_csv('eight_model_fdr.csv').query("mode=='held_out' and budget==0.05")
split = pd.read_csv('eight_model_split.csv')
pairs = split.loc[~split.calibration,'pair'].to_numpy()
models = ['FixedSnpGBLUP','Predictotype']
counts = []
for pair in pairs:
    folders = sorted((Path('results')/f'{pair:02}').glob('*/eight_model_leads.csv'))
    assert len(folders)==4
    events = pd.concat([pd.read_csv(f) for f in folders])
    counts.append([events.loc[(events.model==model)&
                              (events.score<=fdr.loc[fdr.model==model,'threshold'].item()),'hit'].sum()
                   for model in models])
table = pd.DataFrame(counts,columns=models,index=pairs)
assert table.sum().tolist()==[70,62]
delta = (table.FixedSnpGBLUP-table.Predictotype).to_numpy()
rng = np.random.default_rng(480)
strata=[delta[pairs%4==i] for i in range(4)]
boot=sum(rng.choice(s,size=(10000,len(s)),replace=True).sum(axis=1) for s in strata if len(s))
lo,hi=np.quantile(boot,[.025,.975])
table.to_csv('bootstrap_recovery_5pct_pairs.csv',index_label='pair')
pd.DataFrame([dict(pairs=len(pairs),gain=delta.sum(),lower=lo,upper=hi,
                   wins=sum(delta>0),ties=sum(delta==0),losses=sum(delta<0))]).to_csv(
    'bootstrap_recovery_5pct.csv',index=False)
