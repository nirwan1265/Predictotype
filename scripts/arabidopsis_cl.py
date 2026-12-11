"""Cauline leaf number: prepare, select, export (then R models and exploratory GWAS).
Prepare reads small phenotype/ID metadata only. Select runs fresh source-only
PLINK QC/LD and R GWAS. Export subsets existing imputed target dosages.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from arabidopsis_imputation_pilot import BASE
from arabidopsis_trait_cohort import checksum, load_cohort, source_cohort, validate_cohort

SCRIPTS = Path(__file__).resolve().parent


def prepare_cohort(a):
    import math
    import shutil
    import tempfile
    from audit_arabidopsis_nutrients import download, table
    from arabidopsis_trait_cohort import checksum
    root=a.audit_dir.resolve();root.mkdir(parents=True,exist_ok=True)
    raw=root/'arapheno_705_values.json'
    cache=BASE/'trait-coverage-audit/arapheno_705_values.json'
    if not raw.exists() and cache.exists():shutil.copy2(cache,raw)
    values=download('https://arapheno.1001genomes.org/rest/phenotype/705/values.json',raw)
    observed={}
    for row in values:
        sid=str(row['accession_id']);value=float(row['phenotype_value'])
        if not math.isfinite(value) or value==-9:continue
        if value<0:raise ValueError('Negative CL observation')
        if sid in observed:raise ValueError('Duplicate CL accession; resolve replicates before proceeding')
        observed[sid]=value
    fam_ids=[r.split()[1] for r in a.fam.read_text().splitlines()]
    if len(fam_ids)!=len(set(fam_ids)):raise ValueError('Duplicate FAM IDs')
    with (a.genomewide/'chr1/samples.csv').open() as f:roles=list(csv.DictReader(f))
    reference={r['sample'] for r in roles if r['role']=='reference'}
    target=sorted(r['sample'] for r in roles if r['role']=='target')
    train=sorted((set(observed)&set(fam_ids))-set(target))
    evaluation=sorted(set(observed)&set(target))
    if len(train)<10 or len(evaluation)<2:raise ValueError('Insufficient CL phenotype matches')
    source=root/'source_CL_training.csv';target_file=root/'target_CL_observed.csv'
    with tempfile.TemporaryDirectory(prefix='cl-cohort-',dir=root) as tmp:
        tmp=Path(tmp)
        table(tmp/source.name,[dict(IID=s,CL=observed[s]) for s in train],['IID','CL'])
        table(tmp/target_file.name,[dict(sample=s,CL=observed[s]) for s in evaluation],['sample','CL'])
        cohort=dict(trait='CL',source_phenotypes=str(source),target_phenotypes=str(target_file),
            source_sha256=checksum(tmp/source.name),target_sha256=checksum(tmp/target_file.name),
            train_ids=train,target_ids=target,evaluation_ids=evaluation,
            source_phenotype_id=705,target_phenotype_id=705,raw_sha256=checksum(raw),
            phenotype_note='Cauline leaf number (AraPheno 705). Measured outcomes are from the same phenotype study. Held-out accession/genotype-platform evaluation, not independent growing-experiment replication. Unmeasured targets remain NA.',
            prespecified_association=dict(selection='ld',model='rrblup',n_pcs=3,min_maf=0.01,
                scope='Same measured targets for observed-versus-predicted GWAS; exploratory score mapping, not independent validation.'))
        validate_cohort(cohort)
        # Source checksum refers to final path; validate IDs separately before publishing.
        if set(train)&set(target) or not set(target).isdisjoint(reference):raise ValueError('Target/reference overlap')
        manifest=root/'CL_cohort.json'
        if manifest.exists() and json.loads(manifest.read_text())!=cohort:
            raise ValueError('Frozen CL cohort changed; choose a new audit and selection directory')
        for f in (source,target_file):shutil.copy2(tmp/f.name,f)
        source_cohort(cohort,fam_ids,reference,target,{s:observed[s] for s in train})
        manifest.write_text(json.dumps(cohort,indent=2)+'\n')
    report=dict(trait='CL',source_train=len(train),prediction_targets=len(target),
        measured_targets=len(evaluation),unmeasured_targets=len(target)-len(evaluation),
        source_target_overlap=0,phenotype_url='https://arapheno.1001genomes.org/phenotype/705/',
        primary_association=cohort['prespecified_association'],manifest=str(manifest))
    (root/'cohort_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2));print('Prepared metadata only; no selection, fitting or association analysis run.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['prepare','select','export','check-tools'])
    p.add_argument('--audit-dir',type=Path,default=BASE/'cl-phenotype-audit')
    p.add_argument('--genomewide',type=Path,default=BASE/'atpoly-genomewide-imputation')
    p.add_argument('--fam',type=Path,default=BASE/'arabidopsis_1001.fam')
    p.add_argument('--selection-dir',type=Path,default=BASE/'atpoly-cl-ld-gwas-comparison')
    p.add_argument('--plink');p.add_argument('--rscript')
    p.add_argument('--threads',type=int,default=2);p.add_argument('--block-size',type=int,default=2048)
    a=p.parse_args()
    if a.stage=='prepare':
        prepare_cohort(a);return
    if a.stage in ('select','check-tools'):
        command=[sys.executable,str(SCRIPTS/'arabidopsis_ld_gwas_selection.py')]
        for flag,value in [('--plink',a.plink),('--rscript',a.rscript)]:
            if value:command.extend([flag,value])
        if a.stage=='check-tools':
            command.append('--check-tools')
        else:
            manifest=a.audit_dir.resolve()/'CL_cohort.json'
            if not manifest.exists():p.error('First run: python scripts/arabidopsis_cl.py prepare')
            cohort=load_cohort(manifest)
            command.extend(['--cohort',str(manifest),'--source-phenotypes',cohort['source_phenotypes'],
                '--output',str(a.selection_dir.resolve()),'--genomewide',str(a.genomewide.resolve()),
                '--threads',str(a.threads),'--block-size',str(a.block_size)])
    else:
        cfg=json.loads((a.selection_dir/'settings.json').read_text())
        if cfg.get('trait')!='CL' or not cfg.get('cohort'):p.error('Expected CL selection output')
        command=[sys.executable,str(SCRIPTS/'export_arabidopsis_ld_gwas_panels.py'),
            '--selection-dir',str(a.selection_dir.resolve())]
    subprocess.run(command,check=True)


if __name__=='__main__':main()
