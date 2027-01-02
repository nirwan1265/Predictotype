import numpy as np
import torch
from within_fit import rr


def predict_gblup(x, target, y):
    x, target = (np.where(g >= 0, g, np.nan).astype(np.float32) for g in (x, target))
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

    weights = 1 + chi
    weights /= weights.mean()
    weighted = y.mean() + ridge(a*np.sqrt(weights), b*np.sqrt(weights),centered)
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

    return dict(WeightedGBLUP=weighted, FixedSnpGBLUP=fixed_pred)
