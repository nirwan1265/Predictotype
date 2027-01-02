"""Refit the archived Major model and additional baselines on the nominated real transfers."""
import importlib
from pathlib import Path
import sys
import time

from scipy.linalg import eigh
from scipy.stats import spearmanr
from importlib.machinery import SourceFileLoader
import numpy as np
import pandas as pd
import torch
from within_fit import fit, FIXED

base = Path('/share/maize/ntanduk/imputation')
expansion = base/'within16w/expansion3'
cases = ['soybean_protein_0','soybean_protein_1',*[f'barley_{water}_HEA_{direction}'
         for water in ('WL','WW') for direction in (0,1)],'rice_GW5','mouse_Alpl']
name = cases[int(sys.argv[1])]
out = Path('real_results')/name
out.mkdir(parents=True,exist_ok=True)
module = SourceFileLoader('baseline_fit',str(Path('scripts/08_baselines.py').resolve())).load_module()
torch.set_num_threads(1)

if name=='rice_GW5':
    rice = base/'transfer_compare'
    labels = pd.read_csv(base/'within17/cache/RDP1/labels.csv',index_col=0)
    labels.index = labels.index.astype(str)
    markers = pd.read_csv(base/'within17/cache/RDP1/map.csv')
    response = labels.Seed_width
    groups = pd.read_csv(rice/'cache/groups.csv',dtype=str).set_index('sample').group.loc[labels.index]
    src = (groups!='AUS') & response.notna()
    dst = groups=='AUS'
    raw = np.memmap(base/'within17/cache/RDP1/dosage.bin',mode='r',dtype='i1').reshape(len(labels),len(markers))
    x,y,target = raw[src],response[src].to_numpy(),raw[dst]
    ids = labels.index[dst]
    measured = response[dst].dropna()
    archive = pd.read_csv(rice/'results/110/predictions.csv',index_col=0).rename(columns={'M16':'Predictotype'})
    target_g = target[ids.get_indexer(measured.index)]
    arm,pos = markers.chromosome.to_numpy(),markers.position.to_numpy()
    rs = markers.marker.to_numpy() if 'marker' in markers else np.array([f'{c}:{p}' for c,p in zip(arm,pos)])
elif name=='mouse_Alpl':
    mouse = base/'within16w/mouse_x1'
    sys.path.insert(0,str(mouse))
    md = importlib.import_module('mouse_data')
    source,kind,ids,x,y,target,markers = md.training(md.sources.index('B_17829'))
    assert source=='B_17829' and kind=='expanded'
    ids = pd.Index(ids)
    measured = md.group('H_ALP_M')
    archive = pd.read_csv(mouse/kind/source/'M16.csv').set_index('id').rename(columns={'M16':'Predictotype'})
    archive = archive.join(pd.read_csv(mouse/kind/source/'base.csv').set_index('id'))
    target_g = md.XH()[md.sex.index.get_indexer(measured.index)]
    scan_arm,scan_rs = md.hm.chromosome.to_numpy(),md.hm.marker.to_numpy()
    arm,pos = markers.arm.to_numpy(),markers.pos.to_numpy()
else:
    d = np.load(expansion/(name+'.npz'))
    x,y,target = d['X'],d['y'],d['T']
    ids = pd.Index(d['ids'].astype(str))
    archive = pd.read_csv(expansion/'results'/name/'predictions.csv',index_col=0)
    archive.index = archive.index.astype(str)
    measured = archive.measured.loc[ids]
    target_g = target
    scan_arm,scan_rs = d['arm'],d['marker']
    arm,pos = d['arm'],d['pos']

def normalize_ids(frame):
    frame.index = frame.index.astype(str)
    return frame

ids = ids.astype(str)
measured.index = measured.index.astype(str)
archive = normalize_ids(archive).loc[ids]
x = np.where(x>=0,x,np.nan).astype(float)
target = np.where(target>=0,target,np.nan).astype(float)
start = time.monotonic()
loc = None if name.startswith('barley') else (arm,pos)
legacy,_ = fit(*(torch.as_tensor(v,dtype=torch.float32) for v in (x,y,target)),
               loc,470,[FIXED['Combined']])
(out/'legacy_major_seconds.txt').write_text(str(time.monotonic()-start))
pred = archive[['Predictotype','LightGBM','rrBLUP']].copy()
pred['M1_LD_Major'] = legacy[:,-1]
if not (np.allclose(x[np.isfinite(x)],np.round(x[np.isfinite(x)])) and
        np.allclose(target[np.isfinite(target)],np.round(target[np.isfinite(target)]))):
    raise ValueError(f'{name} uses fractional dosage and needs a BayesR-compatible genotype input')
for model,values in module.benchmark(x,target,y,Path('tools/bayesR').resolve(),out).items():
    pred[model] = values
pred.to_csv(out/'predictions.csv',index_label='sample')
pred = pred.loc[measured.index]
summary = pd.DataFrame({'r':pred.corrwith(measured),
                        'rmse':np.sqrt(pred.sub(measured,axis=0).pow(2).mean())})
summary.to_csv(out/'accuracy.csv',index_label='model')
Y = pred.copy()
Y.insert(0,'measured',measured)

if name=='rice_GW5':
    Y.to_csv(out/'score.csv',index_label='sample')
    markers.assign(marker=rs).to_csv(out/'map.csv',index=False)
    target_g.astype('<f4').tofile(out/'target.bin')
    raise SystemExit(0)

sys.path.insert(0,str(expansion))
import mixed as mm
G = np.where(target_g>=0,target_g,np.nan).astype(float)
freq = np.nanmean(G,axis=0)/2
keep = (freq>=.05)&(freq<=.95)&(np.isfinite(G).mean(0)>=.8)&(np.nanstd(G,axis=0)>.01)
freq = freq[keep]
Z = np.nan_to_num(G[:,keep]-2*freq)
rs,arm = scan_rs[keep],scan_arm[keep]
mm.n = len(Y)
mm.ev,mm.U = eigh(Z@Z.T/(2*freq*(1-freq)).sum())
mm.ev = np.maximum(mm.ev,0)
cov = md.sex.loc[measured.index].values if name=='mouse_Alpl' else np.zeros(len(Y))
mm.prepare(cov)
fits = [mm.fit(y) for y in Y.values.T]
P,_ = [np.hstack(v) for v in zip(*(mm.eval_block(Z[:,i:i+384].T,fits) for i in range(0,len(freq),384)))]
np.savez_compressed(out/'scan.npz',p=P,marker=rs,model=Y.columns.to_numpy(str))
g = Z/np.linalg.norm(Z,axis=0)
cutoff = .05/len(rs)
leads = {}
for model,p in zip(Y,P):
    picked = []
    for i in np.argsort(p,kind='stable'):
        if p[i] >= cutoff:
            break
        same = [j for j in picked if arm[j]==arm[i]]
        if not same or np.max((g[:,i]@g[:,same])**2)<.5:
            picked.append(i)
    leads[model] = picked
rows=[]
scores=[]
for model in pred:
    matched=set()
    for lead in leads['measured']:
        for hit in leads[model]:
            ld=float(min(1,(g[:,lead]@g[:,hit])**2)) if arm[lead]==arm[hit] else 0
            if ld>=.5:
                rows.append([model,rs[lead],rs[hit],ld,lead==hit])
                matched.add(lead)
    scores.append([model,len(leads['measured']),len(leads[model]),len(matched)])
pd.DataFrame(rows,columns=['model','measured','predicted','r2','exact']).to_csv(out/'matches.csv',index=False)
pd.DataFrame(scores,columns=['model','measured_leads','called','recovered']).to_csv(out/'recovery.csv',index=False)
