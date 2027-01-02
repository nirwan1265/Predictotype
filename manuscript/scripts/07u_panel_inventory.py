"""Collect panel, trait and sample counts from the archived benchmark summaries."""
import csv
from pathlib import Path

MANUSCRIPT = Path(__file__).resolve().parents[1]
ROOT = MANUSCRIPT.parent
records = {}


def rows(path):
    with (ROOT / path).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def count(value):
    return int(float(value)) if value not in (None, "", "NA") else ""


def add(study, source, target, trait, archive, train="", scored="", group=""):
    key = (study, source, target, trait, group)
    value = (count(train), count(scored), archive)
    if key in records and records[key] != value:
        raise ValueError(f"Conflicting counts for {key}")
    records[key] = value


path = "manuscript/data/benchmark/pooled.csv"
for r in rows(path):
    add("Within-panel prediction", r["panel"], r["panel"], r["trait"], path,
        scored=r["n"], group=r["organism"])

path = "docs/results/transfer_expand17/plan.csv"
for r in rows(path):
    add("Core plant transfer", r["source"], r["target"], r["trait"], path,
        train=r["n_train"], scored=r["n_score"], group=r["hold"])

for i, target in enumerate(("Aus", "Indica", "Temperate Japonica"), start=1):
    path = f"docs/results/transfer17/panel{i}/transfer17.csv"
    for r in rows(path):
        add("Core plant transfer", "C7AIR other groups", f"C7AIR {target}", "Height",
            path, train=r["n_source"], scored=r["n"])

path = "manuscript/data/benchmark/prediction.csv"
for r in rows(path):
    if r["design"] == "cis":
        add("GEUVADIS cis-expression transfer", r["source"], r["target"], r["trait"], path)

path = "manuscript/results/expansion3/all_scores.csv"
for r in rows(path):
    transfer = r["transfer"]
    if transfer == "cattle_fat":
        add("Cattle milk-fat transfer", "F2 cattle", "Mixed-ancestry cattle",
            "Milk fat percentage", path, train=677, scored=r["n"])
        continue
    panel, direction = transfer.rsplit("_", 1)
    if panel.startswith("barley_") and r["trait"] != "HEA":
        continue
    split = int(direction)
    other = 1 - split
    study = "SoyNAM family transfer" if panel.startswith("soybean_") else "Barley family transfer"
    source_n = (2747, 2797)[split] if study == "SoyNAM family transfer" else ""
    trait = panel.removeprefix("soybean_") if study == "SoyNAM family transfer" else "Heading date"
    add(study, f"Family group {split}", f"Family group {other}", trait, path,
        train=source_n, scored=r["n"], group=panel)

path = "manuscript/data/benchmark/mouse/summary.csv"
for r in rows(path):
    add("Mouse within-panel GWAS", "HS", "HS", r["trait"], path, scored=r["n"])

path = "manuscript/results/overnight301/comparisons.csv"
for r in rows(path):
    if r["design"].startswith("mouse"):
        add("Mouse biochemical transfer", r["source"], r["target"], r["trait"], path,
            train=r["train_n"], scored=r["test_n"], group=r["design"])
    else:
        add("Fly starvation resistance", r["source"] or r["comparison"],
            r["target"] or r["comparison"], "Starvation resistance", path,
            scored=r["n"], group=r["comparison"])

path = "manuscript/results/startle/summary.csv"
for r in rows(path):
    add("Fly startle-response GWAS", "DGRP", "DGRP", "Startle response",
        path, scored=171, group=r["sex"])

path = "manuscript/results/mage30/all_scores.csv"
for r in rows(path):
    add("MAGE cis-expression transfer", "EUR donors", "EAS donors", r["symbol"] or r["gene"],
        path, train=142, scored=r["n"], group=r["key"])

add("MAGE lipid-gene case study", "EUR donors", "EAS donors", "SORT1 expression",
    "manuscript/predictotype-supplement.tex", train=142, scored=141)
add("MAGE lipid-gene case study", "EUR donors", "EAS donors", "LDLR expression",
    "manuscript/predictotype-supplement.tex", train=142, scored=141)

path = "manuscript/results/dream_transfer/scores.csv"
for r in rows(path):
    add("DREAM compound-response transfer", "EUR donors", "EAS donors", r["trait"],
        path, train=267, scored=r["n"])

for trait in ("HDL cholesterol", "LDL cholesterol"):
    add("GLGC summary-statistic comparison", "EUR GWAS", "EAS GWAS", trait,
        "manuscript/predictotype-supplement.tex")

out = MANUSCRIPT / "tables" / "supplement_panel_traits.csv"
with out.open("w", newline="", encoding="utf-8") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("study", "source_panel", "target_panel", "trait", "group",
                     "n_train", "n_scored", "archive"))
    for key, value in sorted(records.items()):
        writer.writerow((*key, *value))
print(f"Wrote {len(records)} panel–trait records to {out.name}.")
