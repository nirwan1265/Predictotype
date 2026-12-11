"""Export existing Goodman fingerprint calls outside chromosome 1; no analysis."""
import argparse
import csv
from pathlib import Path
import numpy as np


def export(cache, ids_path, output):
    ids = Path(ids_path).read_text().splitlines()
    with np.load(Path(cache) / 'source_fingerprint.npz') as source:
        positions = source['positions']
    with np.load(Path(cache) / 'target_fingerprint.npz') as target:
        names = target['ids'].tolist()
        if len(set(ids)) != len(ids) or len(set(names)) != len(names):
            raise ValueError('Duplicate sample IDs')
        ix = [names.index(s) for s in ids]
        calls = target['genotypes']
        if calls.shape[0] != len(positions):
            raise ValueError('Fingerprint marker counts differ')
        keep = target['present'] & np.isin(positions[:, 0], [str(i) for i in range(2, 11)])
        G = calls[keep][:, ix].T
    markers = [':'.join(row[:4]) for row in positions[keep]]
    if not markers or len(set(markers)) != len(markers):
        raise ValueError('Missing or duplicate fingerprint markers')
    if not np.isin(G, [-1, 0, 1, 2]).all():
        raise ValueError('Unexpected fingerprint call')
    with open(output, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['sample'] + markers)
        for sample, row in zip(ids, G):
            writer.writerow([sample] + ['NA' if x == -1 else str(x) for x in row])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache', required=True)
    p.add_argument('--ids', required=True)
    p.add_argument('--output', required=True)
    a = p.parse_args()
    export(a.cache, a.ids, a.output)
