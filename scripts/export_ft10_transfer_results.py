"""Archive completed FT10 external predictions and verify scores; never fit models.

Run from any directory. --data-root locates the original user-run folders.
Figure rendering uses the archived CSVs and does not require these local inputs.
"""
import argparse
import csv
import hashlib
import json
import math
import shutil
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = {
    "regional": "atpoly-regional-external-models-15498176d1f57",
    "ld": "atpoly-ld-gwas-rrblup-comparison/atpoly-genomewide-ld-external-models-15498ef32d30",
    "gwas": "atpoly-ld-gwas-rrblup-comparison/atpoly-genomewide-gwas-external-models-1549833ceffa3",
}
MODELS = {"rrblup", "lasso", "elastic_net", "random_forest", "xgboost",
          "svm", "dnn", "cnn", "rnn", "source_mean"}
COUNTS = {"regional": 45803, "ld": 141491, "gwas": 165144}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, message):
    check(math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-9), message)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, default=Path.home() /
                   "Documents/Research/data/Arabidopsis/1001_Genomes_Data")
    a = p.parse_args()
    out = ROOT / "docs/results/ft10_transfer"
    summaries, predictions, provenance, archives = [], [], [], []
    cohort = None
    for selection, run in RUNS.items():
        source = a.data_root / run
        scores = read(source / "summary.csv")
        preds = read(source / "target_predictions.csv")
        phenos = read(source / "inputs/phenotypes.csv")
        check(len(scores) == len(MODELS) and {r["model"] for r in scores} == MODELS,
              f"Incomplete/duplicate model scores: {run}")
        check(len({r['sample'] for r in phenos}) == len(phenos), "Duplicate phenotype IDs")
        train = {r['sample']: float(r['FT10']) for r in phenos if r['role'] == 'source_train'}
        target = {r['sample']: float(r['FT10']) for r in phenos if r['role'] == 'target_test'}
        check(len(train) == 868 and len(target) == 194 and len(phenos) == 1062,
              f"Unexpected cohort: {run}")
        check(not train.keys() & target.keys(), "Source/target overlap")
        check(all(math.isfinite(v) for v in [*train.values(), *target.values()]), "Missing phenotype")
        if cohort is not None:
            check(cohort == (train, target), "Cohorts or outcomes differ across experiments")
        cohort = train, target
        check({r['model'] for r in preds} == MODELS and len(preds) == 1940,
              "Unexpected prediction model coverage")
        for row in scores:
            model = row['model']
            check(row['status'] == 'ok' and not row['error'], f"Failed model: {run}/{model}")
            check((int(row['n_train']), int(row['n']), int(row['n_snps'])) ==
                  (868, 194, COUNTS[selection]), f"Unexpected counts: {run}/{model}")
            pr = [r for r in preds if r['model'] == model]
            check(len(pr) == 194 and {r['sample'] for r in pr} == target.keys(),
                  f"Incomplete/duplicate target predictions: {model}")
            y, yhat = [], []
            for r in pr:
                close(r['observed'], target[r['sample']], "Prediction outcome differs from input")
                y.append(float(r['observed']))
                yhat.append(float(r['predicted']))
            check(all(math.isfinite(v) for v in yhat), "Nonfinite predictions")
            errors = [b - a for a, b in zip(y, yhat)]
            for metric, value in {
                'rmse': math.sqrt(statistics.mean(e * e for e in errors)),
                'mae': statistics.mean(abs(e) for e in errors),
                'bias': statistics.mean(errors),
            }.items():
                close(row[metric], value, f"Score mismatch: {selection}/{model}/{metric}")
            if model == 'source_mean':
                check(len(set(yhat)) == 1 and row['correlation'] == 'NA', "Invalid constant baseline")
                close(yhat[0], statistics.mean(train.values()), "Incorrect source mean")
            else:
                close(row['correlation'], statistics.correlation(y, yhat), "Correlation mismatch")
            family = 'Baseline' if model == 'source_mean' else ('DL' if model in {'dnn','cnn','rnn'} else 'ML')
            summaries.append(dict(selection=selection, family=family, **row, source_run=run))
        predictions.extend(dict(selection=selection, **r) for r in preds)
        for name in ['summary.csv', 'metrics.csv', 'target_predictions.csv',
                     'inputs/phenotypes.csv', 'inputs/settings.json',
                     'inputs/input_checksums.json', 'sessionInfo.txt']:
            path = source / name
            check(path.is_file(), f"Missing archive input: {path}")
            destination = Path('runs') / selection / name
            provenance.append(dict(selection=selection, source_file=f'{run}/{name}',
                                   archive_file=str(destination),
                                   sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            archives.append((path, destination))

    # The combined comparison must agree with the two individual saved runs.
    combined = read(a.data_root / 'atpoly-ld-gwas-rrblup-comparison' /
                    'model-comparison-154985ea0cd01/comparison.csv')
    expected = {(r['selection'], r['model']): r for r in summaries if r['selection'] != 'regional'}
    check(len(combined) == len(expected), 'Incomplete combined comparison')
    check({(r['selection'], r['model']) for r in combined} == set(expected), 'Comparison keys differ')
    for row in combined:
        saved = expected[(row['selection'], row['model'])]
        check(all(row[k] == saved[k] for k in row), 'Combined comparison differs from run scores')

    selection_path = a.data_root / 'atpoly-ld-gwas-rrblup-comparison/selection_summary.json'
    selection_summary = json.loads(selection_path.read_text())
    check(selection_summary['ld_pruned_snps'] == COUNTS['ld'] and
          selection_summary['gwas_selected_snps'] == COUNTS['gwas'], 'Selection counts differ')
    provenance.append(dict(selection='ld_and_gwas',
                           source_file=str(selection_path.relative_to(a.data_root)),
                           archive_file='selection_summary.json',
                           sha256=hashlib.sha256(selection_path.read_bytes()).hexdigest()))
    archives.append((selection_path, Path('selection_summary.json')))

    # Publish only after every run has passed validation. Archive originals unchanged.
    out.mkdir(parents=True, exist_ok=True)
    for source, destination in archives:
        dest = out / destination
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)
        check(source.read_bytes() == dest.read_bytes(), 'Archive copy mismatch')
    write(out / 'summary.csv', summaries)
    write(out / 'target_predictions.csv', predictions)
    write(out / 'provenance.csv', provenance)
    for selection in RUNS:
        write(out / f'{selection}_summary.csv', [r for r in summaries if r['selection'] == selection])
    print(f'Archived {len(summaries)} scores and {len(predictions)} target predictions to {out}')
    print('All metrics verified against saved predictions. No models, GWAS or imputation were run.')


if __name__ == '__main__':
    main()
