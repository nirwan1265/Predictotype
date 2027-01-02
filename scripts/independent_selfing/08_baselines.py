"""Source-GWAS baselines and BayesR on aligned diploid genotypes."""
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd
import torch
from within_fit import rr


def benchmark(x, target, y, binary, audit):
    avg = np.nanmean(x, axis=0)
    keep = (np.nanstd(x, axis=0) > 1e-6) & np.isfinite(avg)
    x, target, avg = x[:, keep], target[:, keep], avg[keep]
    a, b = (np.nan_to_num(v - avg) for v in (x, target))
    centered = y - y.mean()
    u, _, _ = np.linalg.svd(a @ a.T, full_matrices=False)
    cov = np.column_stack((np.ones(len(y)), u[:, :3]))
    q, _ = np.linalg.qr(cov)
    residual = a - q @ (q.T @ a)
    adjusted_y = centered - q @ (q.T @ centered)
    norm = np.linalg.norm(residual, axis=0)
    r = np.divide(adjusted_y @ residual, norm * np.linalg.norm(adjusted_y),
                  out=np.zeros_like(norm), where=norm > 1e-8)
    chi = (len(y) - 5) * r**2 / np.maximum(1-r**2, 1e-10)

    def ridge(train, test, response):
        return rr(*(torch.as_tensor(z, dtype=torch.float32) for z in (train,test,response))).numpy()

    start = time.monotonic()
    weights = 1 + chi
    weights /= weights.mean()
    weighted = y.mean() + ridge(a*np.sqrt(weights), b*np.sqrt(weights),centered)
    weighted_seconds = time.monotonic()-start
    start = time.monotonic()
    selected = []
    for j in np.argsort(-chi, kind='stable'):
        if norm[j] < 1e-8:
            continue
        if selected and np.any(np.abs(residual[:,selected].T@residual[:,j])/(norm[selected]*norm[j]) >= np.sqrt(.5)):
            continue
        selected.append(j)
        if len(selected) >= max(1,int(np.ceil(a.shape[1]*.01))):
            break
    # Estimate the fixed effects by GLS with source REML estimated on their complement.
    background = np.ones(a.shape[1],bool)
    background[selected] = False
    design = np.column_stack((np.ones(len(y)),a[:,selected]))
    basis, singular, _ = np.linalg.svd(design,full_matrices=True)
    orthogonal = basis[:,sum(singular>singular[0]*1e-10):]
    g = a[:,background]
    projected = orthogonal.T@g
    from scipy.optimize import minimize_scalar
    s,u = np.linalg.eigh(projected@projected.T)
    s = np.maximum(s,0)
    z = u.T@orthogonal.T@y
    def objective(l):
        d = s+np.exp(l)
        return len(z)*np.log(np.sum(z*z/d))+np.log(d).sum()
    penalty = np.exp(minimize_scalar(objective,bounds=(-20.72,20.72),method='bounded').x)
    covariance = g@g.T+np.eye(len(y))*penalty
    inv_design = np.linalg.solve(covariance,design)
    fixed = np.linalg.lstsq(design.T@inv_design,inv_design.T@y,rcond=None)[0]
    alpha = np.linalg.solve(covariance,y-design@fixed)
    fixed_pred = np.column_stack((np.ones(len(b)),b[:,selected]))@fixed+b[:,background]@(g.T@alpha)
    fixed_seconds = time.monotonic()-start

    start = time.monotonic()
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        # BayesR trains on source rows only. Missing calls use BayesR's code 3.
        np.savetxt(work/'train.txt',np.where(np.isfinite(x),x,3),fmt='%d',delimiter='')
        np.savetxt(work/'train.phe',y)
        (work/'train.map').write_text(''.join(f'1 m{i} 0 {i+1}\n' for i in range(len(avg))))
        if not np.allclose(x[np.isfinite(x)],np.rint(x[np.isfinite(x)]),atol=1e-6):
            raise ValueError('BayesR requires integer genotype calls')
        with (audit/'bayesr_stdout.log').open('w') as log:
            subprocess.run([str(binary),'-file','train','-out','fit','-numit','10000',
                            '-burnin','5000','-seed','480'],cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True)
        effects = np.loadtxt(work/'fit.param',skiprows=1,ndmin=2)[:,-1]
        freq = np.nanmean(x,axis=0)/2
        mean = float((work/'fit.model').read_text().splitlines()[0].split()[1])
        bayes = mean + (b/np.sqrt(2*freq*(1-freq)))@effects
        for name in ('fit.model','fit.log'):
            (audit/name).write_bytes((work/name).read_bytes())
    pd.DataFrame({'model':['WeightedGBLUP','FixedSnpGBLUP','BayesR'],
                  'seconds':[weighted_seconds,fixed_seconds,time.monotonic()-start]}).to_csv(audit/'baseline_runtime.csv',index=False)
    return dict(WeightedGBLUP=weighted,FixedSnpGBLUP=fixed_pred,BayesR=bayes)


if __name__=='__main__':
    pair,trait,direction = sys.argv[1:]
    data = Path('data')/pair
    out = Path('results')/pair/f'{trait}_{direction}'
    y = pd.read_csv(data/f'{trait}_phenotype.csv').y.to_numpy()
    g = np.fromfile(data/'genotypes.bin',np.int8).reshape(len(y),-1).astype(float)
    src,dst = np.split(np.arange(len(y)),2)[::1-2*int(direction)]
    result = benchmark(g[src],g[dst],y[src],Path('tools/bayesR').resolve(),out)
    assert np.isfinite(list(result.values())).all()
    pd.DataFrame({'id':dst+1,**result}).to_csv(out/'extra_baselines.csv',index=False)
