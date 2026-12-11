"""Download and audit Arabidopsis nutrient phenotypes; no GWAS or model fitting.

Preserves raw AraPheno observations; averages source replicates within accession,
then excludes every target accession before producing candidate training labels.
The resulting files describe an exploratory P31 cohort, not an approved claim of
independent-study replication or a ready-made substitute for FT10 pipeline inputs.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tarfile

API = 'https://arapheno.1001genomes.org/rest'
BASE = Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data'


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False)+'\n')


def download(url, path):
    # Cache downloads for reproducibility. curl uses the system certificate store.
    if not path.exists():
        temporary = path.with_suffix(path.suffix+'.partial')
        subprocess.run(['curl','--fail','--location','--retry','2','--max-time','60',
                        '--silent','--show-error',url,'-o',str(temporary)],check=True)
        json.loads(temporary.read_text())
        temporary.replace(path)
    return json.loads(path.read_text())


def accession_means(rows):
    groups = defaultdict(list)
    observation_ids = set()
    for r in rows:
        oid = r.get('obs_unit_id')
        if oid is not None:
            if oid in observation_ids:
                raise ValueError('Duplicate observation ID in downloaded phenotype')
            observation_ids.add(oid)
        try:
            value = float(r['phenotype_value'])
        except (TypeError, ValueError):
            continue
        if math.isfinite(value) and value != -9:
            groups[str(r['accession_id'])].append(value)
    return {s:dict(P31=sum(v)/len(v), n_observations=len(v)) for s,v in groups.items()}


def local_p31(archive):
    with tarfile.open(archive,'r|gz') as tar:
        for member in tar:
            if Path(member.name).name != 'phenotypes.pheno' or not member.isfile():
                continue
            f = tar.extractfile(member)
            names = f.readline().decode().split()
            ix = names.index('P31'); result = {}
            for line in f:
                row = line.decode().split(); value = float(row[ix])
                if math.isfinite(value) and value != -9:
                    if row[1] in result: raise ValueError('Duplicate local P31 sample')
                    result[row[1]] = value
            return result, names
    raise ValueError('No phenotypes.pheno in archive')


def table(path, rows, fields):
    with path.open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)


def audit(output, fam, archive, imputation):
    output.mkdir(parents=True,exist_ok=True)
    catalog = download(API+'/phenotype/list.json',output/'arapheno_catalog.json')
    keywords = ('nitrogen','nitrate','ammonium')
    nitrogen = [r for r in catalog if any(k in ' '.join(str(r.get(f) or '') for f in
                ('name','to_name','scoring','study')).lower() for k in keywords)]
    candidates = [r for r in catalog if r.get('to_name') == 'phosphorus concentration']
    dump(output/'candidate_metadata.json',dict(nitrogen=nitrogen,phosphorus=candidates))
    raw = {i:download(f'{API}/phenotype/{i}/values.json',output/f'arapheno_{i}_values.json')
           for i in (273,65,1392)}
    means = {i:accession_means(rows) for i,rows in raw.items()}
    fam_ids = [line.split()[1] for line in fam.read_text().splitlines()]
    if len(fam_ids)!=len(set(fam_ids)): raise ValueError('Duplicate FAM IDs')
    fam_set = set(fam_ids)
    roles = list(csv.DictReader((imputation/'chr1/samples.csv').open()))
    imputed = {r['sample'] for r in roles if r['role']=='target'}
    reference = {r['sample'] for r in roles if r['role']=='reference'}
    target, headers = local_p31(archive)
    remote = {s:r['P31'] for s,r in means[65].items()}
    if target != remote: raise ValueError('AtPoly P31 differs from downloaded AraPheno 65')
    training_ids = sorted((set(means[273]) & fam_set) - set(target))
    if set(training_ids)&set(target): raise ValueError('Training/test overlap')
    summaries = []
    for i in (273,65,1392):
        metadata = next(r for r in catalog if r['phenotype_id']==i)
        ids = set(means[i])
        summaries.append(dict(phenotype_id=i,name=metadata['name'],study=metadata['study'],
            measurements=len(raw[i]),unique_accessions=len(ids),matched_1001=len(ids&fam_set),
            in_existing_imputed_targets=len(ids&imputed),
            observations_per_accession=dict(sorted(Counter(r['n_observations'] for r in means[i].values()).items()))))
    table(output/'source_P31_means_all.csv',
          [dict(IID=s,**means[273][s]) for s in sorted(means[273])],['IID','P31','n_observations'])
    table(output/'source_P31_training.csv',
          [dict(IID=s,**means[273][s]) for s in training_ids],['IID','P31','n_observations'])
    table(output/'target_P31.csv',
          [dict(sample=s,P31=target[s]) for s in sorted(target)],['sample','P31'])
    table(output/'excluded_source_target_overlap.csv',
          [dict(sample=s) for s in sorted(set(means[273])&fam_set&set(target))],['sample'])
    report = dict(trait='leaf phosphorus concentration (P31)',
        nitrogen_catalog_matches=len(nitrogen),nitrogen_search_fields=['name','to_name','scoring','study'],
        nitrogen_search_keywords=list(keywords),datasets=summaries,
        recommended_candidate=dict(source_phenotype_id=273,target_phenotype_id=65,
            source_training_accessions=len(training_ids),target_accessions=len(target),
            excluded_shared_source_genotyped_accessions=len(set(means[273])&fam_set&set(target)),
            train_test_overlap=0,targets_already_imputed=len(set(target)&imputed),
            target_ids_in_imputation_reference=len(set(target)&reference),
            training_ids_in_current_imputation_reference=len(set(training_ids)&reference),
            training_ids_outside_current_imputation_reference=sorted(set(training_ids)-reference)),
        local_target_values_equal_arapheno=True,
        limits=[
            '352 unique accessions, not 2702 independent samples: source values include replicates and repeated controls.',
            'Source values are unweighted within-accession arithmetic means; raw observations retained. Batch adjustment is not available in this export.',
            'Concentration unit is generic in AraPheno 273/65; do not assume mg/g or microgram/g without original-source verification.',
            'Study 16 pools ionomics work; independence from Atwell measurements has not been established from metadata. Exact shared accession IDs are excluded.',
            'Exact-ID exclusion does not resolve aliases or genotype duplicates.',
            'P31 requires a frozen trait-specific cohort and explicit P31 outcome column; do not pass these files to the default FT10 workflow.',
            'Phosphorus needs fresh training-only QC, LD and GWAS. Do not use FT10-selected marker lists.',
            'Existing target imputation includes all P31 targets and excludes their exact IDs from the reference. It can be subset without repeating imputation.',
            'No phenotype-driven transformations, phenotype correlations, GWAS, imputation or prediction models were run.'
        ])
    dump(output/'audit.json',report)
    paths=[output/'arapheno_catalog.json']+[output/f'arapheno_{i}_values.json' for i in raw]
    dump(output/'provenance.json',dict(audit_time_utc=datetime.now(timezone.utc).isoformat(),
        fam=str(fam.resolve()),archive=str(archive.resolve()),imputation=str(imputation.resolve()),
        downloads=[dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
            url=API+'/phenotype/list.json' if p.name=='arapheno_catalog.json' else
                API+'/phenotype/'+p.name.split('_')[1]+'/values.json') for p in paths]))
    print(json.dumps(report,indent=2))
    print('Saved:',output)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=BASE/'phosphorus-phenotype-audit')
    p.add_argument('--fam',type=Path,default=BASE/'arabidopsis_1001.fam')
    p.add_argument('--archive',type=Path,default=Path.home()/'Downloads/AtPolyDB_call_method_75_Horton2012.tar.gz')
    p.add_argument('--imputation',type=Path,default=BASE/'atpoly-genomewide-imputation')
    a=p.parse_args();audit(a.output,a.fam,a.archive,a.imputation)
