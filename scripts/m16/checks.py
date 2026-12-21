import torch
from features import redundancy, summaries

a = torch.tensor([-1.0, -1.0, 1.0, 1.0])
b = torch.tensor([-1.0, 1.0, -1.0, 1.0])
x = torch.column_stack([a, a, b, a * 0])
torch.testing.assert_close(
    redundancy(x), torch.tensor([0.25, 0.25, 0.5, 0.0], dtype=torch.double)
)
torch.manual_seed(480)
s = torch.randn(500, 11)
o = torch.randn(500)
orig = torch.column_stack(
    [
        s.std(1, unbiased=False),
        (s.sign() == o[:, None].sign()).float().mean(1),
        (s - o[:, None]).abs().mean(1),
    ]
)
orig = (orig - orig.mean(0)) / orig.std(0, unbiased=False).clamp_min(1e-7)
torch.testing.assert_close(
    orig.double(),
    summaries(s, o, torch.ones(11, dtype=torch.double) / 11),
    rtol=1e-5,
    atol=2e-6,
)
torch.testing.assert_close(
    summaries(s[:, :2], o, redundancy(torch.stack([a, b], 1))),
    summaries(s[:, [0, 0, 1]], o, redundancy(x[:, :3])),
)
print("Duplicate, constant, and uniform summary checks passed.")

import numpy as np
from calibration import threshold, supported_score
from features import preprocess
from predict import MarkerScale, choose

np.testing.assert_allclose(
    supported_score(
        [0.03, 0.01, 0.02, np.nan],
        [-1, 1, 0, 1],
        [0.005, 0.05, 0.01, 0.02],
        [-1, -1, 1, 1],
    ),
    [0.03, 1, 1, 1],
)
assert threshold(np.arange(1, 100) / 100) == 0.05
assert choose(np.ones((3, 6))) == 0
raw = torch.randint(0, 3, (32, 40)).float()
raw[:, 0] = 0
raw[0, 1] = torch.nan
y = torch.randn(32)
oof = torch.randn(32, 11)
_, _, f, ld, transform, _, _ = preprocess(raw, y, oof, None, redundancy(oof))
assert f.shape == (39, 16) and ld.min() >= 1 and torch.isfinite(f).all()
assert MarkerScale()(f).shape == (39,)
assert torch.isfinite(transform(raw)).all()
print("GWAS support, threshold, Major share, LD and marker encoder checks passed.")
