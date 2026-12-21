"""Training-only marker features and LD-adjusted kernel scales."""
import numpy as np
import torch


def redundancy(oof):
    centered = oof.double() - oof.double().mean(0)
    norms = centered.norm(dim=0)
    valid = norms > 1e-10
    if not valid.any():
        raise ValueError("No varying source predictions")
    u = centered / norms.clamp_min(1e-10)
    r2 = (u.T @ u).square()
    mass = valid.double() / r2.sum(1).clamp_min(1.0)
    return mass / mass.sum()


def summaries(slopes, obs, weights):
    mean = slopes.double() @ weights
    variance = (slopes.double() - mean[:, None]).square() @ weights
    agreement = (slopes.sign() == obs[:, None].sign()).double() @ weights
    discrepancy = (slopes - obs[:, None]).abs().double() @ weights
    stats = torch.column_stack((variance.sqrt(), agreement, discrepancy))
    return (stats - stats.mean(0)) / stats.std(0, unbiased=False).clamp_min(1e-7)


def ld_score(z, loc):
    # Every pair within the nearest 50 markers per side and 250 kb.
    n, m = z.shape
    if loc is None:
        # Unmapped panels use all other markers. Bound memory and visit
        # off-diagonal blocks only once, including contributions to both ends.
        result = z.new_ones(m)
        width = 2048
        for i in range(0, m, width):
            a = slice(i, i + width)
            for j in range(i, m, width):
                b = slice(j, j + width)
                block = z[:, a].T @ z[:, b]
                block.div_(n).square_().sub_(1 / (n - 1)).clamp_min_(0)
                if i == j:
                    block.fill_diagonal_(0)
                else:
                    result[b] += block.sum(0)
                result[a] += block.sum(1)
        return result
    c, p = loc
    idx = np.lexsort((p, c))
    result = torch.ones(m)
    for left in range(0, m, 256):
        right = min(m, left + 256)
        i = idx[left:right]
        j = idx[max(0, left - 50) : min(m, right + 50)]
        dist = np.arange(left, right)[:, None] - np.arange(
            max(0, left - 50), min(m, right + 50)
        )
        keep = (
            (abs(dist) <= 50)
            & (dist != 0)
            & (c[i, None] == c[j])
            & (abs(p[i, None] - p[j]) <= 250000)
        )
        r2 = (z[:, i].T @ z[:, j] / n).square()
        result[i] += ((r2 - 1 / (n - 1)).clamp_min(0) * torch.from_numpy(keep)).sum(1)
    return result


def preprocess(raw, y, oof, loc, weights):
    mu, sigma = y.mean(), y.std()
    y = (y - mu) / sigma
    avg = torch.nanmean(raw, 0).nan_to_num()
    x = (raw - avg).nan_to_num()
    sd = x.square().mean(0).sqrt()
    j = torch.where(sd > 1e-6)[0]
    z = x / sd.clamp_min(1e-6)
    obs = z.T @ (y - y.mean()) / len(y)
    predictions = (oof - mu) / sigma
    slopes = z.T @ (predictions - predictions.mean(0)) / len(y)
    freq = avg[j] / 2
    f = torch.column_stack((obs[j], slopes[j], torch.minimum(freq, 1 - freq)))
    f = (f - f.mean(0)) / f.std(0, unbiased=False).clamp_min(1e-7)
    f = torch.column_stack(
        (f[:, :-1].double(), summaries(slopes[j], obs[j], weights), f[:, -1].double())
    )
    ld = ld_score(
        z[:, j], None if loc is None else tuple(v[j.numpy()] for v in loc)
    ).double()
    del z
    p = avg[j] / 2
    den = (2 * p * (1 - p)).sum().sqrt()
    x = x[:, j].double() / den

    def transform(tx):
        return (
            ((tx - avg) / sd.clamp_min(1e-6)).nan_to_num()[:, j].double() * sd[j] / den
        )

    return x, y.double(), f, ld, transform, mu, sigma


def mix(g, ld, order, spec):
    alpha, fraction, gamma = spec
    w = g * ld[:, None].pow(-alpha)
    if not alpha and not gamma:
        return g
    bg = w.square()
    bg = bg / bg.mean(0)
    if not gamma:
        return bg.sqrt()
    top = order[: max(1, round(len(g) * fraction))]
    major = torch.zeros_like(bg)
    major[top] = bg[top]
    return ((1 - gamma) * bg + gamma * major / major.mean(0)).sqrt()
