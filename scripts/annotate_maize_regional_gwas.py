"""Annotate regional AGPv4 GWAS hits by gene-body overlap or distance <=25 kb.

Python standard library only. No GWAS/model fitting or literature assignments.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
from urllib.parse import unquote


def read(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows, fields):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def chromosome(value):
    return value[3:] if value.lower().startswith('chr') else value


def genes(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    result = {}
    header = []
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#'):
                header.append(line.strip())
                continue
            row = line.rstrip('\n').split('\t')
            if len(row) != 9 or row[2] != 'gene':
                continue
            attr = dict(part.split('=', 1) for part in row[8].split(';') if '=' in part)
            attr = {k: unquote(v) for k, v in attr.items()}
            gene = dict(gene_id=attr.get('gene_id', attr.get('ID', '').removeprefix('gene:')),
                        gene_start=int(row[3]), gene_end=int(row[4]), strand=row[6],
                        description=attr.get('description', ''))
            if not gene['gene_id']:
                raise ValueError('Gene without identifier')
            result.setdefault(chromosome(row[0]), []).append(gene)
    if not any('AGPv4' in h for h in header):
        raise ValueError('GFF header does not identify AGPv4; verify genome build')
    return result, header


def nearby(gene_list, pos, window):
    result = []
    for gene in gene_list:
        distance = max(gene['gene_start'] - pos, pos - gene['gene_end'], 0)
        if distance <= window:
            result.append(dict(gene, distance_bp=distance,
                               relation='overlap' if distance == 0 else 'nearby'))
    return result


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def run(root, gff, window, output=None, primary_column='p_primary'):
    if window < 0:
        raise ValueError('Negative annotation window')
    design = json.loads((root / 'design.json').read_text())
    if not isinstance(design.get('trait'), str) or not design['trait'].strip() or design.get('genome_build') != 'AGPv4':
        raise ValueError('Expected a named maize trait on AGPv4 coordinates')
    if primary_column not in ('p_primary', 'p_batch'):
        raise ValueError('Unsupported primary significance column')
    annotation, header = genes(gff)
    out = output if output is not None else root / 'gene_annotation'
    out.mkdir(exist_ok=True, parents=True)
    columns = ['model', 'marker', 'chromosome', 'position', 'ref', 'alt', 'p_value',
               'p_primary', 'p_bonferroni_model', 'q_bh_model']
    if primary_column == 'p_batch':
        columns.append('p_batch')
    gene_columns = ['gene_id', 'gene_start', 'gene_end', 'strand', 'description', 'distance_bp', 'relation']
    hit_sets = {name: [] for name in ('observed_primary', 'predicted_primary', 'within_scan_bonferroni', 'within_scan_fdr')}
    inputs = [root / 'design.json', root / 'summary.csv', gff]
    for scan in read(root / 'summary.csv'):
        if scan['status'] != 'ok':
            continue
        path = root / (scan['model'] + '_associations.csv')
        inputs.append(path)
        for row in read(path):
            chrom = chromosome(row['chromosome'])
            if chrom not in annotation:
                raise ValueError(f'Chromosome {chrom} absent from annotation')
            hit = {k: scan['model'] if k == 'model' else row[k] for k in columns}
            def significant(key):
                try:
                    return float(row[key]) < .05
                except ValueError:
                    return False
            if significant(primary_column):
                hit_sets['observed_primary' if scan['model'] == 'observed' else 'predicted_primary'].append(hit)
            if significant('p_bonferroni_model'):
                hit_sets['within_scan_bonferroni'].append(hit)
            if significant('q_bh_model'):
                hit_sets['within_scan_fdr'].append(hit)
    counts = {}
    for name, hits in hit_sets.items():
        expanded = []
        candidates = {}
        for hit in hits:
            matches = nearby(annotation[chromosome(hit['chromosome'])], int(hit['position']), window)
            if not matches:
                matches = [dict.fromkeys(gene_columns, '')]
                matches[0]['relation'] = 'no_gene_within_window'
            for gene in matches:
                expanded.append(dict(hit, **gene))
                if gene['gene_id']:
                    key = gene['gene_id']
                    entry = candidates.setdefault(key, dict(gene_id=key, chromosome=hit['chromosome'],
                        gene_start=gene['gene_start'], gene_end=gene['gene_end'], description=gene['description'],
                        models=set(), markers=set(), min_p_value=1., min_distance_bp=window))
                    entry['models'].add(hit['model']); entry['markers'].add(hit['marker'])
                    entry['min_p_value'] = min(entry['min_p_value'], float(hit['p_value']))
                    entry['min_distance_bp'] = min(entry['min_distance_bp'], gene['distance_bp'])
        write(out / f'{name}_snps.csv', hits, columns)
        write(out / f'{name}_snp_genes.csv', expanded, columns + gene_columns)
        rows = []
        for entry in candidates.values():
            rows.append(dict(entry, models=';'.join(sorted(entry['models'])),
                             markers=';'.join(sorted(entry['markers']))))
        rows.sort(key=lambda r: (r['min_p_value'], r['gene_id']))
        write(out / f'{name}_candidate_genes.csv', rows,
              ['gene_id', 'chromosome', 'gene_start', 'gene_end', 'description', 'models', 'markers', 'min_p_value', 'min_distance_bp'])
        counts[name] = dict(model_snp_hits=len(hits), unique_genes=len(rows))
    (out / 'provenance.json').write_text(json.dumps(dict(window_bp=window, primary_column=primary_column, gff_header=header,
        counts=counts, files=[dict(path=str(p.resolve()), sha256=sha(p)) for p in inputs]), indent=2) + '\n')
    (out / 'README.md').write_text(
        '# Maize positional annotation\n\n'
        f'AGPv4, 1-based inclusive gene bodies; distance <= {window:,} bp from either boundary. '
        'Overlap has distance zero. Nearby genes are not established regulatory targets. '
        'No genes outside the requested window are included.\n\n'
        f'Primary significance reads the {primary_column} column. '
        'Observed primary hits normally use within-scan Bonferroni <0.05. Predicted primary hits use '
        'Bonferroni over the requested predicted scans and markers. Broader within-scan Bonferroni and BH '
        'tables are separate; these combine model labels, not evidence of independent replication. '
        'Each set includes SNPs, expanded SNP–gene rows and unique candidate genes. Empty tables mean '
        'no hits at that threshold. Inspect ../summary.csv for failed/skipped scans.\n\n'
        'Predicted-score associations are exploratory and circular; they do not independently validate '
        'trait biology. Descriptions are copied from the GFF3, often only gene IDs. '
        'No functional consequences or literature roles are inferred.\n')
    print(json.dumps(dict(output_dir=str(out), counts=counts), indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gwas-dir', type=Path, required=True)
    p.add_argument('--gff', type=Path, default=Path.home() / 'Documents/Research/data/Maize/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz')
    p.add_argument('--window-bp', type=int, default=25000)
    p.add_argument('--output', type=Path)
    p.add_argument('--primary-column', choices=('p_primary', 'p_batch'), default='p_primary')
    args = p.parse_args()
    run(args.gwas_dir.expanduser(), args.gff.expanduser(), args.window_bp,
        args.output.expanduser() if args.output else None, args.primary_column)
