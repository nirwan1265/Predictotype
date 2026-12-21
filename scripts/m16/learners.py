"""Source-only base learners for the M16 per-marker features."""
import os, subprocess, tempfile, time
from pathlib import Path
import numpy as np
import torch
from scipy.optimize import minimize_scalar
from sklearn.ensemble import RandomForestRegressor
from sklearn.svm import SVR
from xgboost import XGBRegressor


def bayes(a, y, b, seed):
    start = time.monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = Path(tmp) / "fit.bin", Path(tmp) / "effects.bin"
        with src.open("wb") as stream:
            y.numpy().astype("<f8").tofile(stream)
            a.numpy().astype("<f8").tofile(stream)
        subprocess.run(
            [
                os.environ.get("RSCRIPT", "Rscript"),
                Path(__file__).with_name("bayes_oof.R"),
                src,
                str(len(y)),
                str(a.shape[1]),
                dst,
                str(seed),
            ],
            check=True,
        )
        effects = np.fromfile(dst, "<f8").reshape(4, a.shape[1] + 1)
    print("Bayesian quartet seconds", round(time.monotonic() - start, 2), flush=True)
    return torch.from_numpy(b.numpy() @ effects[:, 1:].T + effects[:, 0]).float()


def kernels(a, y, b):
    # Compare centered, scaled additive and additive-by-additive kernels.
    # Use a fixed 50:50 mixture for multi-kernel GBLUP, median-distance RBF for RKHS.
    a, b = a.double(), b.double()
    k, c = a @ a.T / a.size(1), b @ a.T / a.size(1)
    v = k.diag()
    dist = (v[:, None] + v - 2 * k).clamp_min(0)
    cross = (b.square().mean(1)[:, None] + v - 2 * c).clamp_min(0)
    h = dist.triu(1)
    scale = h[h > 0].median().clamp_min(1e-8)

    def center(K, C):
        m = K.mean(0)

        def adjust(M):
            return M - M.mean(1, keepdim=True) - m + m.mean()

        d = adjust(K).diag().mean().clamp_min(1e-10)
        return adjust(K) / d, adjust(C) / d

    def solve(pair):
        K, C = pair
        return C @ torch.linalg.solve(K + torch.eye(len(K), dtype=K.dtype), y.double())

    add = center(k, c)
    epi = center(k.square(), c.square())
    blend = tuple((u + v) / 2 for u, v in zip(add, epi))
    rbf = center(torch.exp(-dist / scale), torch.exp(-cross / scale))
    return torch.column_stack([solve(pair) for pair in [epi, blend, rbf]]).float()


def extra(a, y, b, seed):
    post = bayes(a, y, b, seed)
    epi, multi, rbf = kernels(a, y, b).split(1, 1)
    return torch.cat([post[:, :3], epi, multi, post[:, 3:], rbf], 1)


def rr(a, b, y):
    # REML with a fixed intercept removed via a Householder reflection.
    n = len(y)
    v = torch.ones(n, dtype=torch.float64)
    v[0] += n**0.5
    v /= v.norm()
    k = (a @ a.T).double()
    k -= 2 * v[:, None] * (v @ k)
    k -= 2 * (k @ v)[:, None] * v
    s, u = torch.linalg.eigh(k[1:, 1:])
    s = s.numpy().clip(0)
    t = y.double()
    z = (u.T @ (t - 2 * v * (v @ t))[1:]).numpy()

    def obj(l):
        d = s + np.exp(l)
        return (n - 1) * np.log((z * z / d).sum()) + np.log(d).sum()

    l = minimize_scalar(obj, bounds=(-20.72, 20.72), method="bounded").x
    d = torch.cat([torch.zeros(1), u @ torch.from_numpy(z / (s + np.exp(l)))])
    return (b.double() @ (a.double().T @ (d - 2 * v * (v @ d)))).float()


def predict(raw, y, test, seed):
    mu = y.mean()
    scale = y.std()
    assert scale > 0
    y = (y - mu) / scale
    avg = torch.nanmean(raw, 0).nan_to_num()
    a = (raw - avg).nan_to_num()
    b = (test - avg).nan_to_num()
    sd = a.std(0)
    ok = sd > 1e-6
    a, b = a[:, ok], b[:, ok]
    preds = [rr(a, b, y)]
    a /= sd[ok]
    b /= sd[ok]
    for m in [
        RandomForestRegressor(
            n_estimators=32, max_features=0.1, n_jobs=1, random_state=seed
        ),
        XGBRegressor(
            n_estimators=30,
            max_depth=3,
            n_jobs=1,
            colsample_bytree=0.2,
            random_state=seed,
        ),
        SVR(),
    ]:
        preds.append(
            torch.as_tensor(m.fit(a.numpy(), y.numpy()).predict(b.numpy())).float()
        )
    more = extra(a, y, b, seed)
    return mu + scale * torch.column_stack([*preds, more])
