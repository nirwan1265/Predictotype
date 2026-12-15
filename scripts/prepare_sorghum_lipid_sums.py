"""Prepare matched lipid-class outcomes; no genotypes, fitting or GWAS.

Input species are log10(SpATS fitted intensity + 1), as documented by the
source repository's P0_make_prediction_pheno.py. Outputs are private inputs,
not intended for public version control.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def class_sum(row, columns):
    values = [float(row[c]) for c in columns]
    if not values or any(not math.isfinite(v) or v < 0 for v in values):
        raise ValueError('Expected finite nonnegative log10(intensity + 1) species')
    # Undo each species' pseudocount before summing, then add it once.
    intensity = math.fsum(math.expm1(v * math.log(10)) for v in values)
    return math.log1p(intensity) / math.log(10)


def prepare(source, output):
    if output.exists():
        raise FileExistsError('Use a fresh output directory: ' + str(output))
    mapping = read(source / 'prediction_name_map.csv')
    data = {t: read(source / f'{t}_log10_species_and_class_sums.csv') for t in ('CTL', 'LIN')}
    species = {}
    sums = {}
    for trial in data:
        ids = [r['LineRaw'] for r in data[trial]]
        assert len(ids) == len(set(ids)) and all(ids), 'Duplicate or empty accession ID'
        species[trial] = {r['name']: r for r in mapping if r['trial'] == trial and r['type'] == 'species'}
        assert len(species[trial]) == sum(r['trial'] == trial and r['type'] == 'species' for r in mapping)
        sums[trial] = {r['lipid_class']: r for r in mapping if r['trial'] == trial and r['type'] == 'class_sum'}
        assert all(r['column'] in data[trial][0] for r in species[trial].values())
    classes = sorted(set(sums['CTL']) & set(sums['LIN']))
    members, audit = {}, []
    for cls in classes:
        sets = {t: {n for n, r in species[t].items() if r['lipid_class'] == cls} for t in data}
        common = sorted(sets['CTL'] & sets['LIN'])
        if not common:
            raise ValueError('No shared measured species for ' + cls)
        members[cls] = common
        audit.append(dict(lipid_class=cls,CTL_species=len(sets['CTL']),LIN_species=len(sets['LIN']),
                          shared_species=len(common),identical_original_members=sets['CTL']==sets['LIN']))
    maximum_error = 0.0
    prepared = {}
    for trial, rows in data.items():
        prepared[trial] = []
        for row in rows:
            result = dict(sample=row['LineRaw'])
            for cls in classes:
                original = [r['column'] for r in species[trial].values() if r['lipid_class'] == cls]
                reconstructed = class_sum(row, original)
                error = abs(reconstructed - float(row[sums[trial][cls]['column']]))
                maximum_error = max(maximum_error, error)
                if error > 1e-8:
                    raise ValueError('Species and supplied sums disagree: ' + trial + '/' + cls)
                result['Sum_' + cls] = class_sum(row, [species[trial][n]['column'] for n in members[cls]])
            prepared[trial].append(result)
    output.mkdir(parents=True)
    for trial, rows in prepared.items():
        write(output / f'{trial}_matched_class_sums.csv', rows)
        write(output / f'{trial}_original_class_sums.csv',
              [dict(sample=r['LineRaw'], **{sums[trial][c]['column']:r[sums[trial][c]['column']] for c in classes})
               for r in data[trial]])
    write(output / 'class_membership_audit.csv', audit)
    write(output / 'shared_class_members.csv',
          [dict(lipid_class=c,name=n,CTL_column=species['CTL'][n]['column'],LIN_column=species['LIN'][n]['column'])
           for c in classes for n in members[c]])
    models = ('rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn')
    write(output / 'outcomes.csv', [dict(condition=t,trait='Sum_'+c,n_phenotypes=len(prepared[t]),
                                       scale='log10(sum of shared species intensities + 1)')
                                   for t in prepared for c in classes])
    write(output / 'prediction_tasks.csv', [dict(condition=t,trait='Sum_'+c,model=m)
                                           for t in prepared for c in classes for m in models])
    report = dict(conditions={t:len(rs) for t,rs in prepared.items()},classes=len(classes),
                  shared_accessions=len({r['sample'] for r in prepared['CTL']} & {r['sample'] for r in prepared['LIN']}),
                  shared_class_species=sum(map(len,members.values())),outcomes=2*len(classes),
                  proposed_prediction_fits=2*len(classes)*len(models),
                  max_original_sum_reconstruction_error=maximum_error,
                  source_files=[dict(name=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                                for p in sorted(source.glob('*.csv'))],
                  environment_covariates_used=False,
                  status='Phenotypes prepared; genotype audit and imputation validation required before fitting',
                  interpretation='Separate CTL-like and LIN-like trial predictions; no target measured accuracy implied')
    (output / 'phenotype_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=Path.home()/'Documents/Github/SAP-Lipidomics-Database/data/prediction_pheno')
    p.add_argument('--output',type=Path,default=Path('sorghum-lipids-inputs'))
    a=p.parse_args()
    print(json.dumps(prepare(a.source.expanduser(),a.output.expanduser()),indent=2))
