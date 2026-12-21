import sys, tarfile, gzip, io, pickle, itertools
from calibration import supported_score
from pathlib import Path
import pandas as pd, numpy as np

models = ["rrBLUP", "M1_LD", "M1_LD_Major", "M16_AdaptiveMajor_LD_RW"]


def scans(tag):
    with tarfile.open(tag / "archive.tar.gz", "r|gz") as ar:
        for f in ar:
            if f.name.endswith(".gwas.csv.gz"):
                d = pd.read_csv(
                    io.BytesIO(gzip.decompress(ar.extractfile(f).read())), index_col=0
                )
                assert d.index.is_unique and np.isfinite(d.values).all()
                yield int(Path(f.name).name[1]), d


def pack(d, p):
    assert ((p >= 0) & (p <= 1)).all()
    i = np.flatnonzero(p <= 0.005)
    if not len(i):
        i = np.array([p.argmin()])
    idx = i[np.argsort(p[i], kind="stable")]
    return (
        len(p),
        p[idx],
        d.chromosome.values[idx],
        d.position.values[idx],
        np.array(d.index[idx], dtype="S24"),
    )


def make(n):
    assert 0 <= n < 180
    Path("out").mkdir(exist_ok=True)
    j = n // 2
    records = []
    for arch, q in itertools.product(["A", "AD", "AE"], [10, 50, 200, 500]):
        mask = ["visible", "masked"][n % 2]
        t = arch + str(q)
        dirs = [Path("results") / str(j) / f"{t}_{mask}_{b}" for b in range(2)]
        for pair in zip(*map(scans, dirs)):
            assert pair[0][0] == pair[1][0]
            for b in [0, 1]:
                h, d = pair[b]
                # The opposite scan's measured column is this direction's source.
                s = pair[1 - b][1]
                u = s[["measured_p", "measured_beta"]].reindex(d.index)
                key = (j, t, mask, b, h)
                records.append((key, "source", pack(s, s.measured_p.values)))
                records.append((key, "measured", pack(d, d.measured_p.values)))
                for m in models:
                    p = d[m + "_p"].values
                    records.append((key, m, pack(d, p)))
                    joint = supported_score(
                        u.measured_p.values,
                        u.measured_beta.values,
                        p,
                        d[m + "_beta"].values,
                    )
                    records.append((key, m + "_support", pack(d, joint)))
    assert len(records) == 1200
    path = Path("out") / f"{n}.gz"
    with gzip.open(path.with_suffix(".tmp"), "wb", compresslevel=1) as w:
        pickle.dump(records, w, protocol=5)
    path.with_suffix(".tmp").replace(path)
    print(n, len(records), "OK")


if __name__ == "__main__":
    make(int(sys.argv[1]))
