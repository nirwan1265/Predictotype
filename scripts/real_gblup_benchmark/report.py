"""Summarize complete pairs and retain an audit of unavailable comparisons."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path.cwd()
rows = []
for mode, filename in [('within','within.csv'),('transfer','transfers.csv')]:
    for j, meta in pd.read_csv(filename).iterrows():
        paths = [root/'results'/mode/f'{i}.csv' for i in (range(5*j,5*j+5) if mode=='within' else [j])]
        common = dict(mode=mode,task=j,species=meta.get('species',meta.get('organism')),
                      trait=meta.trait,panel=meta.get('panel',meta.get('design')))
        if not all(p.exists() for p in paths):
            rows.append(dict(**common,status='missing'))
            continue
        frames=[pd.read_csv(p) for p in paths]
        pooled=pd.concat(frames)
        if mode=='within':
            assert pooled.id.is_unique and len(pooled)==meta.n
            expected=pooled.Predictotype.corr(pooled.measured)
            assert abs(expected-meta.Predictotype)<1e-5
        else:
            expected=meta.r
        for metric in ['pooled','mean_fold'] if mode=='within' else ['transfer']:
            for baseline in ['WeightedGBLUP','FixedSnpGBLUP']:
                r = (np.mean([f[baseline].corr(f.measured) for f in frames]) if metric=='mean_fold'
                     else pooled[baseline].corr(pooled.measured))
                ref = (np.mean([f.Predictotype.corr(f.measured) for f in frames]) if metric=='mean_fold'
                       else expected)
                rows.append(dict(**common,metric=metric,baseline=baseline,r=r,Predictotype=ref,
                                 difference=ref-r,status='ok' if np.isfinite(r) else 'undefined'))
scores=pd.DataFrame(rows)
scores.to_csv('paired_scores.csv',index=False)
valid=scores.query("status=='ok'")
rng=np.random.default_rng(480)
out=[]
for (mode,metric,baseline), group in valid.groupby(['mode','metric','baseline']):
    for species,g in [('All',group),*group.groupby('species')]:
        # All rice transfers share the RDP1 or C7AIR group across tasks.
        # All human transfers share training donors. The maize and Arabidopsis
        # transfers each form a connected source/target component.
        clusters=list(g.groupby('panel' if mode=='within' else 'species').difference)
        values=[v.to_numpy() for _,v in clusters]
        bounds=[np.nan,np.nan]
        if len(values)>1:
            draws=rng.integers(len(values),size=(10_000,len(values)))
            bounds=np.quantile([np.median(np.concatenate([values[k] for k in draw])) for draw in draws],[.025,.975])
        v=g.difference
        out.append(dict(mode=mode,metric=metric,baseline=baseline,species=species,tasks=len(v),
                        clusters=len(values),wins=sum(v>=1e-8),ties=sum(abs(v)<1e-8),
                        losses=sum(v<=-1e-8),median=v.median(),mean=v.mean(),
                        median_ci_low=bounds[0],median_ci_high=bounds[1]))
pd.DataFrame(out).to_csv('summary.csv',index=False)
