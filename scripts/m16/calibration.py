"""Post-prediction screen. Supply aligned effects and a matched training null."""
import math
import numpy as np


def supported_score(source_p, source_beta, target_p, target_beta):
    """Match alleles and marker order first. Missing evidence gets score one."""
    p, b, q, c = [
        np.asarray(v, dtype=float)
        for v in (source_p, source_beta, target_p, target_beta)
    ]
    if p.ndim != 1 or any(v.shape != p.shape for v in (b, q, c)):
        raise ValueError("Expected four aligned vectors")
    for v in (p, q):
        if ((v < 0) | (v > 1)).any():
            raise ValueError("P-values must be in [0,1]")
    available = np.isfinite(p) & np.isfinite(q) & np.isfinite(b) & np.isfinite(c)
    return np.where(available & (np.sign(b) * np.sign(c) > 0), np.maximum(p, q), 1.0)


def threshold(null_minima, alpha=0.05):
    """One minimum per null scan. Call only scores strictly below this cutoff."""
    x = np.asarray(null_minima, dtype=float)
    if x.ndim != 1 or not 0 < alpha < 1 or not ((x >= 0) & (x <= 1)).all():
        raise ValueError("Invalid scan minima or alpha")
    k = math.floor((len(x) + 1) * alpha)
    if k < 1:
        raise ValueError("Too few null scans for this alpha")
    return np.sort(x)[k - 1]
