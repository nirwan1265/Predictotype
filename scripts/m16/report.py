from pathlib import Path
from collections import defaultdict
import gzip, pickle
from calibration import threshold

Path("report").mkdir(exist_ok=True)
import numpy as np, pandas as pd
from functools import lru_cache


def records():
    for i in range(180):
        with gzip.open(f"out/{i}.gz", "rb") as f:
            rows = pickle.load(f)
        assert len(rows) == 1200
        yield from rows


@lru_cache(None)
def truth(j, t):
    r = pd.read_csv(f"data/{j}/{t}_truth.csv")
    return r.chromosome.values, r.position.values, set(r.marker.astype("S24"))


null = defaultdict(list)
for (j, t, mask, b, h), m, (_, p, *_) in records():
    if not h:
        null[m].append((j % 5, p[0]))
limits = {}
levels = [0.01, 0.05, 0.10]
for m, a in null.items():
    assert len(a) == 4320
    for k in range(5):
        u = sorted(p for f, p in a if f != k)
        assert len(u) == 3456
        for alpha in levels:
            # Reject strictly below kth smallest training minimum.
            cut = threshold(u, alpha)
            assert 0 < cut < 0.005, (m, k, alpha, cut)
            limits[m, k, alpha] = cut
pd.DataFrame(
    [(*k, v) for k, v in limits.items()], columns=["model", "fold", "alpha", "cut"]
).to_csv("report/thresholds.csv", index=False)
print("Thresholds OK")


def scores(j, t, h, p, c, x, ids, maxn):
    ct, xt, genes = truth(j, t) if h else (None, None, set())
    used = set()
    leads = []
    hits = 0
    ans = [(0, 0, 0, 0)]
    for i in range(maxn):
        hits += int(ids[i] in genes)
        if not any(c[i] == c[l] and abs(x[l] - x[i]) <= 250000 for l in leads):
            leads.append(i)
            if h:
                distance = abs(xt - x[i])
                candidates = np.flatnonzero((ct == c[i]) & (distance <= 250000))
                avail = [z for z in candidates if z not in used]
                if avail:
                    used.add(min(avail, key=distance.__getitem__))
        ans.append((len(leads), len(used), hits, i + 1))
    return ans


rows = []
for (j, t, mask, b, h), m, (total, p, c, x, ids) in records():
    cuts = [limits[m, j % 5, l] for l in levels]
    ns = list(p.searchsorted(cuts))
    if not m.endswith("_support"):
        ns.append(p.searchsorted(0.05 / total, side="right"))
    stats = scores(j, t, h, p, c, x, ids, max(ns))
    for level, n in zip(["1%", "5%", "10%", "Bonf"], ns):
        rows.append((j, t, mask, b, h, m, level, *stats[n]))
d = pd.DataFrame(
    rows, columns="j trait mask src h model level leads recovered exact snps".split()
)
d["split"] = np.take([10, 35, 100], d.j // 30)
d["FP"] = d.leads - d.recovered
d["FDP"] = d.FP / d.leads.clip(lower=1)
d["any"] = d.leads.gt(0)
d["null"] = d.h.eq(0)
d["exact"] = d.exact.where(d["mask"] == "visible")
d["SNP_FDP"] = (d.snps - d.exact) / d.snps.clip(lower=1)
assert len(d) == 21600 * 36
for label, keys in [
    ("summary", []),
    ("mask", ["mask"]),
    ("split", ["split"]),
    ("pairs", ["j"]),
]:
    cols = ["level", "model"] + keys
    z = (
        d[d.null]
        .groupby(cols)
        .agg(null_n=("any", "size"), FWER=("any", "mean"), null_leads=("leads", "sum"))
    )
    r = (
        d[~d.null]
        .groupby(cols)
        .agg(
            n=("any", "size"),
            recovered=("recovered", "sum"),
            unmatched=("FP", "sum"),
            calls=("leads", "sum"),
            FDR=("FDP", "mean"),
            exact=("exact", "sum"),
            SNP_FDR=("SNP_FDP", "mean"),
        )
    )
    r["precision"] = r.recovered / r.calls
    z.join(r).to_csv("report/" + label + ".csv")
print(
    pd.read_csv("report/summary.csv")
    .query('level=="5%"')
    .round(4)
    .to_string(index=False)
)
d.to_csv(
    "report/scans.csv.gz", index=False, compression=dict(method="gzip", compresslevel=1)
)
