"""Build model and design summaries from the two simulation archives and calibration report."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np

CURRENT = "M16_AdaptiveMajor_LD_RW"
FACTORS = ["H2", "split", "arch", "planned", "mask", "source"]
KEY = ["rep_id", *FACTORS, "model"]
NAMES = {CURRENT: "Predictotype"}
PANEL = ["rrBLUP", CURRENT]
INDIVIDUAL = ["rrBLUP", "RF", "XGBoost", "SVR"]
DESIGN = {
    "H2": "Heritability",
    "split": "Generations apart",
    "arch": "Genetic effects",
    "planned": "Causal SNPs",
    "mask": "Causal markers",
    "source": "Training direction",
}
LABELS = {
    "A": "Additive",
    "AD": "Additive + dominance",
    "AE": "Additive + interactions",
    "visible": "Visible",
    "masked": "Hidden",
}


def load(path, models):
    d = pd.read_csv(path)
    d = d[d.model.isin(models)]
    assert len(d) == len(models) * 43200 and d.valid.all() and np.isfinite(d.r).all()
    assert not d.duplicated(KEY + ["rule"]).any()
    assert d.groupby(KEY[:-1] + ["rule"]).size().eq(len(models)).all()
    b = d[d.rule == "bonferroni"].set_index(KEY)
    t = d[d.rule == "top10"].set_index(KEY)
    assert b.index.equals(t.index) and t.leads.eq(10).all()
    return b.assign(top10=t.recovered, any_hit=b.leads.gt(0)).reset_index()


def summary(d, cols):
    s = (
        d[d.H2 > 0]
        .groupby(cols)
        .agg(
            scans=("r", "size"),
            mean_r=("r", "mean"),
            regions=("recovered", "mean"),
            top10=("top10", "mean"),
            unmatched=("unmatched", "mean"),
        )
    )
    if "H2" not in cols:
        s = s.join(
            d[d.H2 == 0]
            .groupby(cols)
            .agg(null_scans=("r", "size"), FWER=("any_hit", "mean"))
        )
    return s.reset_index()


def table(headers, rows, directions):
    lines = [
        "| " + " | ".join(headers) + " |",
        "|" + "".join("---|" if x == 0 else "---:|" for x in directions),
    ]
    vals = [f([r[i] for r in rows]) if f else None for i, f in enumerate(directions)]
    for r in rows:
        row = []
        for i, v in enumerate(r):
            if isinstance(v, str):
                cell = v
            elif "FWER" in headers[i]:
                cell = f"{v:.2%}"
            elif isinstance(v, int):
                cell = f"{v:,}"
            else:
                cell = f"{v:.4f}"
            if v == vals[i]:
                cell = f"<ins><strong>{cell}</strong></ins>"
            row.append(cell)
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


def overall(d, models):
    a = summary(d, ["model"]).set_index("model").loc[models]
    assert a.scans.eq(17280).all() and a.null_scans.eq(4320).all()
    return table(
        ["Model", "Mean r ↑", "Regions per scan ↑", "Top 10 matches ↑", "Null FWER ↓"],
        [
            [NAMES.get(m, m), r.mean_r, r.regions, r.top10, r.FWER]
            for m, r in a.iterrows()
        ],
        [0, max, max, max, min],
    )


def compare(d, models):
    # One winner per row, ignoring rounding.
    lines = [
        "| Setting | " + " | ".join(NAMES.get(m, m) for m in models) + " |",
        "|---|" + "---:|" * len(models),
    ]
    for name in FACTORS:
        a = summary(d, [name, "model"]).pivot(
            index=name, columns="model", values="mean_r"
        )[models]
        for k, r in a.iterrows():
            label = LABELS.get(k, k)
            if name == "source":
                label = ["A → B", "B → A"][k]
            if name == "H2":
                label = f"{k:.0%}"
            lines.append(
                f"| {DESIGN[name]} · {label} | "
                + " | ".join(
                    f"<ins><strong>{v:.4f}</strong></ins>"
                    if v == r.max()
                    else f"{v:.4f}"
                    for v in r
                )
                + " |"
            )
    return "\n".join(lines)


def calibrated(path):
    d = pd.read_csv(path)
    d = d[
        (d.level == "5%") & d.model.isin([CURRENT + "_support", "rrBLUP_support"])
    ].copy()
    d["arch"] = d.trait.str.extract("([A-Z]+)")
    d["planned"] = d.trait.str.extract("([0-9]+)").astype(int)
    d["source"] = d.src
    d["H2"] = d.h / 10
    assert (
        len(d) == 43200
        and not d.duplicated(["j", "trait", "mask", "src", "h", "model"]).any()
    )
    d = d[d.h > 0]
    a = d.groupby("model")[["recovered", "FP", "exact"]].sum()
    assert a.loc[CURRENT + "_support"].tolist() == [11259, 11889, 9119]
    assert a.loc["rrBLUP_support"].tolist() == [2358, 4070, 1652]
    rows = []
    for f in FACTORS:
        for k, g in d.groupby(f):
            label = LABELS.get(k, k)
            if f == "source":
                label = ["A → B", "B → A"][k]
            if f == "H2":
                label = f"{k:.0%}"
            z = g.groupby("model")[["recovered", "FP", "planned"]].sum()
            u, v = z.loc["rrBLUP_support"], z.loc[CURRENT + "_support"]
            assert u.planned == v.planned
            rows.append(
                [
                    f"{DESIGN[f]} · {label}",
                    *[
                        int(i)
                        for i in (u.planned, u.recovered, v.recovered, u.FP, v.FP)
                    ],
                ]
            )
    return table(
        [
            "Setting",
            "Causal opportunities",
            "rrBLUP recovered",
            "Predictotype recovered",
            "rrBLUP unmatched",
            "Predictotype unmatched",
        ],
        rows,
        [0, 0, 0, 0, 0, 0],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in (
        "independent_metrics",
        "baseline_metrics",
        "calibration_scans",
        "output",
    ):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    for prefix, path, models in [
        ("prediction", args.independent_metrics, PANEL),
        ("individual", args.baseline_metrics, INDIVIDUAL),
    ]:
        d = load(path, models)
        (out / (prefix + ".md")).write_text(
            overall(d, models) + "\n\n" + compare(d, models) + "\n"
        )
        for suffix, cols in [("signal", FACTORS), ("null", FACTORS[1:])]:
            if suffix == "signal":
                z = summary(d, cols + ["model"])
            else:
                z = (
                    d[d.H2 == 0]
                    .groupby(cols + ["model"])
                    .agg(null_scans=("r", "size"), FWER=("any_hit", "mean"))
                    .reset_index()
                )
            z.model = z.model.replace(NAMES)
            z.to_csv(out / f"{prefix}_{suffix}.csv", index=False)
    (out / "supported.md").write_text(calibrated(args.calibration_scans) + "\n")
