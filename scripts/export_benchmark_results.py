"""Archive user-run CSV outputs and rebuild tables. Never fits models.
Run from repository root: python3 scripts/export_benchmark_results.py
Local run folders are required for re-export; plotting uses committed CSVs only.
"""
import csv
import math
import statistics
import shutil
from pathlib import Path

RUNS = {
    'Arabidopsis': ['arabidopsis-ft10-five-splits-154984f324167',
                    'arabidopsis-ft10-ml-five-splits-15498416b8b7d'],
    'Maize': ['maize-five-splits-13e382ff42a3e', 'maize-ml-five-splits-1549817faf826',
              'maize-dnn-five-splits-154986a5ec825', 'maize-cnn-five-splits-1549824a44cf1',
              'maize-rnn-five-splits-154983b8d3d71'],
    'Wheat': ['wheat-ml-five-splits-154985db99316', 'wheat-dnn-five-splits-154984267b96c',
              'wheat-cnn-five-splits-154986c01134c', 'wheat-rnn-five-splits-1549826b3d040'],
    'Rice': ['rice-ml-five-splits-15498391d59ee', 'rice-dnn-five-splits-1549835fb358d',
             'rice-cnn-five-splits-1549850fbbfe9', 'rice-rnn-five-splits-15498334bc03b']}
OUT = Path('docs/results')

def read(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

# Validate all required inputs before changing archived outputs.
for runs in RUNS.values():
    for run in runs:
        for name in ['per_split_metrics.csv', 'summary.csv', 'test_predictions.csv']:
            if not (Path(run) / name).is_file():
                raise FileNotFoundError(Path(run) / name)

rows, unique = [], {}
for dataset, runs in RUNS.items():
    for run in runs:
        for r in read(Path(run) / 'per_split_metrics.csv'):
            key = (dataset, r.get('selection', 'all'), r['model'], r['split'], r['seed'])
            if key in unique:
                old = unique[key]
                assert r['status'] == old['status']
                for m in ['n', 'correlation', 'rmse', 'mae']:
                    assert math.isclose(float(r[m]), float(old[m]), rel_tol=1e-10, abs_tol=1e-10), (key, m)
                continue  # Identical reused rrBLUP baselines count only once.
            row = dict(dataset=dataset, selection=key[1], source_run=run)
            for k in ['split', 'seed', 'model', 'n', 'correlation', 'rmse', 'mae', 'status', 'error']:
                row[k] = r[k]
            row['n_markers'] = r.get('n_markers', r.get('n_snps', ''))
            rows.append(row)
            unique[key] = row

summaries = []
for dataset, selection, model in dict.fromkeys((r['dataset'],r['selection'],r['model']) for r in rows):
    group = [r for r in rows if (r['dataset'],r['selection'],r['model']) == (dataset,selection,model)]
    assert len(group) == 5 and {int(r['seed']) for r in group} == set(range(123,128))
    ok = [r for r in group if r['status'] == 'ok']
    s = dict(dataset=dataset, selection=selection, model=model,
             family='DL' if model in ['dnn','cnn','rnn'] else 'ML',
             successful_splits=len(ok), failed_splits=len(group)-len(ok))
    for metric in ['correlation','rmse','mae']:
        vals = [float(r[metric]) for r in ok if r[metric] and math.isfinite(float(r[metric]))]
        s[metric+'_n'] = len(vals)
        s[metric+'_mean'] = statistics.mean(vals) if vals else ''
        s[metric+'_sd'] = statistics.stdev(vals) if len(vals)>1 else ''
    s['source_run'] = group[0]['source_run']
    summaries.append(s)

OUT.mkdir(parents=True, exist_ok=True)
write(OUT/'benchmark_splits.csv', rows)
write(OUT/'benchmark_summary.csv', summaries)
for dataset in RUNS:
    write(OUT/f'{dataset.lower()}_summary.csv', [r for r in summaries if r['dataset']==dataset])
    write(OUT/f'{dataset.lower()}_splits.csv', [r for r in rows if r['dataset']==dataset])
for runs in RUNS.values():
    for run in runs:
        target = OUT/'runs'/run
        target.mkdir(parents=True, exist_ok=True)
        # Includes predictions, paired differences, original summaries and QC/checksums.
        for file in Path(run).glob('*.csv'):
            shutil.copy2(file, target/file.name)
print(f'Archived {sum(map(len,RUNS.values()))} runs; {len(rows)} unique split scores, {len(summaries)} summaries.')
