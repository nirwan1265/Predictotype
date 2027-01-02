from pathlib import Path
import numpy as np
import pandas as pd

folders=sorted(p.parent for p in Path('results').glob('*/*/eight_model_r.csv'))
assert len(folders)==120
prediction=pd.concat([pd.read_csv(p/'eight_model_r.csv').assign(pair=int(p.parent.name),scan=p.name) for p in folders])
assert len(prediction)==960
events=pd.concat([pd.read_csv(p/'eight_model_leads.csv').assign(pair=int(p.parent.name),scan=p.name) for p in folders])
events['hit']=events.hit.astype(int)
keys=['model','pair','scan']
events=events.sort_values(keys+['rank'])
events['fdp']=(1-events.hit).groupby([events[k] for k in keys]).cumsum()/events['rank']
events['delta']=events.groupby(keys).fdp.diff().fillna(events.fdp)

def curve(e,n):
    out=e.groupby('score',sort=True).agg(recovered=('hit','sum'),calls=('hit','size'),fdp=('delta','sum')).cumsum()
    out['FDR']=out.pop('fdp')/n
    out['unmatched']=out.calls-out.recovered
    return out

def evaluate(e,t,n):
    x=e[e.score<=t]
    return dict(recovered=int(x.hit.sum()),unmatched=int(len(x)-x.hit.sum()),FDR=x.delta.sum()/n)

rng=np.random.default_rng(60479)
# Stratify by sample size and marker density. Every pair stays intact.
calibration=[]
for k, count in enumerate([4,4,4,3]):
    calibration.extend(rng.choice(np.arange(k,30,4),count,replace=False))
rows=[];curves=[]
for model,g in events.groupby('model'):
    for mode,training,validation in [('descriptive',g,g),('held_out',g[g.pair.isin(calibration)],g[~g.pair.isin(calibration)])]:
        n=120 if mode=='descriptive' else 60
        c=curve(training,n)
        if mode=='descriptive':
            curves.append(c.assign(model=model))
        for budget in [.05,.10]:
            valid=c[c.FDR<=budget]
            cutoff=valid.index.max() if len(valid) else -1
            rows.append(dict(model=model,mode=mode,budget=budget,threshold=cutoff,
                             at_score_cap=cutoff==c.index.max(),**evaluate(validation,cutoff,n)))
pd.concat(curves).to_csv('eight_model_curve.csv')
pd.DataFrame(rows).to_csv('eight_model_fdr.csv',index=False)
prediction.to_csv('eight_model_prediction.csv',index=False)
pd.DataFrame({'pair':range(30),'calibration':[k in calibration for k in range(30)]}).to_csv('eight_model_split.csv',index=False)
