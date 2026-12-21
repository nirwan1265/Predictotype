"""Predictotype + adaptive Major + LD + redundancy weighting."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.model_selection import KFold
from threadpoolctl import threadpool_limits
from features import mix, preprocess, redundancy
from learners import predict

GRID = [0, 0.01, 0.05, 0.10, 0.20, 0.40]
# Preserve initialization shared with M1-14. Four new columns start at zero.
FEATURE_MAP = [0, 1, 4, 5, 6, 7, 8, 9, None, None, None, None, 10, 11, 12, 13]


class MarkerScale(nn.Module):
    def __init__(self):
        super().__init__()
        torch.manual_seed(123)
        self.encoder = nn.Sequential(nn.Linear(14, 4), nn.Tanh())
        self.main = nn.Linear(4, 1)
        self.double()
        old = self.encoder[0]
        layer = nn.Linear(16, 4).double()
        with torch.no_grad():
            layer.bias.copy_(old.bias)
            layer.weight.zero_()
            for j, k in enumerate(FEATURE_MAP):
                if k is not None:
                    layer.weight[:, j].copy_(old.weight[:, k])
        self.encoder[0] = layer

    def forward(self, f):
        g = 1 + 0.5 * self.main(self.encoder(f)).flatten().tanh()
        return g / g.square().mean().sqrt()


def solve(x, g, b, pre):
    # Independent preconditioned conjugate gradient solves, one column per model.
    # Form X diag(g^2) X' only implicitly.
    v = torch.zeros_like(b)
    r = b.clone()
    d = pre @ r
    rz = (d * r).sum(0)
    threshold = 1e-16 * b.square().sum(0)
    gg = g.square()
    for i in range(60):
        a = d + x @ (gg * (x.T @ d))
        scale = rz / (d * a).sum(0).clamp_min(1e-100)
        v += d * scale
        r -= a * scale
        if (r.square().sum(0) <= threshold).all():
            return v
        z = pre @ r
        new = (z * r).sum(0)
        d = z + d * (new / rz.clamp_min(1e-100))
        rz = new
    raise RuntimeError("PCG did not converge")


def train(x, f, y, ld, shares):
    # Fixed penalty ridge with learned scales. Rank Major SNPs after PC adjustment.
    n, m = x.shape
    networks = nn.ModuleList([MarkerScale() for share in shares])
    optim = torch.optim.AdamW(networks.parameters(), lr=0.01, weight_decay=0.05)
    K = x @ x.T
    pre = torch.linalg.inv(K + torch.eye(n, dtype=x.dtype))
    pc = torch.linalg.eigh(K)[1][:, -3:]
    q = torch.linalg.qr(torch.cat((torch.ones_like(y[:, None]), pc), 1))[0]

    def resid(v):
        return v - q @ (q.T @ v)

    # Residualize both variables. Scale each residualized genotype to unit variance.
    ss = x.square().sum(0) - (q.T @ x).square().sum(0)
    keep = ss > 1e-12
    norm = (ss.clamp_min(1e-12) * n).rsqrt() * keep
    obs = (x.T @ resid(y)) * norm
    scale = obs.square().mean().sqrt()
    obs = obs / scale
    order = obs.abs().argsort(descending=True)

    target = y[:, None].expand(n, len(networks))
    for step in range(51):
        g = torch.stack([net(f) for net in networks], 1)
        g = torch.cat(
            [
                mix(w, ld, order, (0.25, 0.01, share))
                for w, share in zip(g.split(1, 1), shares)
            ],
            1,
        )
        with torch.no_grad():
            dual = solve(x, g, target, pre)
            xtd = x.T @ dual
            if step == 50:
                return g.square() * xtd
            # Exact derivative of optimized ridge plus scale regularization.
            grad = -2 * g * xtd.square() / n + 0.2 * (g - 1) / m
        optim.zero_grad()
        g.backward(grad)
        optim.step()


def choose(loss):
    # Conservative paired one-SE heuristic, applied separately per ranking.
    best = loss.mean(0).argmin()
    gaps = loss - loss[:, [best]]
    se = gaps.std(axis=0, ddof=1) / np.sqrt(len(loss))
    return GRID[np.flatnonzero(gaps.mean(0) <= se)[0]]


def fit_weighted(raw, y, loc, target, ids, out):
    audit = []
    losses = []
    splits = list(KFold(3, shuffle=True, random_state=2026).split(raw)) + [
        (np.arange(len(raw)), None)
    ]
    for a, b in splits:
        oof = torch.full((len(a), 11), float("nan"))
        for k, (u, v) in enumerate(KFold(3, shuffle=True, random_state=470).split(a)):
            assert not np.intersect1d(u, v).size
            oof[v] = predict(raw[a[u]], y[a[u]], raw[a[v]], 470 + k)
        assert torch.isfinite(oof).all()
        weights = redundancy(oof)
        audit.append(weights.tolist())
        x, t, f, ld, transform, mu, sd = preprocess(raw[a], y[a], oof, loc, weights)
        assert f.shape[1] == 16 and torch.isfinite(f).all()
        shares = GRID if b is not None else [choose(np.stack(losses))]

        coef = train(x, f, t, ld, shares)
        pred = (
            mu + sd * (transform(raw[b] if b is not None else target()) @ coef)
        ).numpy()
        assert np.isfinite(pred).all()
        if b is not None:
            losses.append(((pred - y[b, None].numpy()) ** 2).mean(0))
        else:
            pd.DataFrame({"id": ids, "M16": pred[:, 0]}).to_csv(
                out / "M16.csv", index=False
            )
            pd.DataFrame(np.stack(losses), columns=GRID).to_csv(
                out / "M16_cv.csv", index=False
            )
            pd.DataFrame(
                audit, columns="rrBLUP RF XGB SVR A B Cpi Epi Multi BL RKHS".split()
            ).to_csv(out / "weights.csv", index=False)
            (out / "share.txt").write_text(str(shares[0]))
            print("DONE", shares, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--map", type=Path)
    args = parser.parse_args()

    def read(path):
        import csv

        with path.open(encoding="utf-8-sig") as file:
            header = next(csv.reader(file))
        if header[0] != "id" or len(set(header)) != len(header) or "" in header:
            raise ValueError("Use id first and unique nonempty column names")
        d = pd.read_csv(path, dtype={"id": str}).set_index("id", verify_integrity=True)
        if d.empty or d.index.hasnans:
            raise ValueError("Expected samples with nonmissing IDs")
        return d

    a, b = read(args.source), read(args.target)
    y = torch.tensor(a.pop("y").to_numpy(float), dtype=torch.float32)
    if len(y) < 12 or not torch.isfinite(y).all() or y.std() == 0:
        raise ValueError("Expected at least 12 finite source outcomes with variation")
    if a.index.intersection(b.index).size or not a.columns.equals(b.columns):
        raise ValueError(
            "Require disjoint sample IDs and identical ordered genotype columns without target y"
        )

    def dosage(d):
        x = torch.tensor(d.to_numpy(float), dtype=torch.float32)
        if ((x < 0) | (x > 2)).any():
            raise ValueError("Expected dosage in [0,2] or missing")
        return x

    x, z = dosage(a), dosage(b)
    loc = None
    if args.map:
        m = read(args.map).loc[a.columns]
        if (
            m.chromosome.isna().any()
            or not np.isfinite(m.position.to_numpy(float)).all()
        ):
            raise ValueError("Invalid marker coordinates")
        loc = (m.chromosome.astype(str).values, m.position.to_numpy(float))
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(1)
    with threadpool_limits(limits=1):
        fit_weighted(x, y, loc, lambda: z, b.index, args.output)


if __name__ == "__main__":
    main()
