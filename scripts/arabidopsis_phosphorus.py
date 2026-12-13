"""P31 workflow. User runs each stage: prepare, select, export (then R models).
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


def read_values(path, id_column):
    # Used only at cohort preparation, before the separate selection stage.
    import math
    with path.open() as f:rows = list(csv.DictReader(f))
    ids = [r[id_column] for r in rows]
    if len(ids)!=len(set(ids)) or any(not s for s in ids):raise ValueError('Duplicate/blank phenotype IDs')
    if any(not math.isfinite(float(r['P31'])) or float(r['P31'])==-9 for r in rows):
        raise ValueError('Missing/invalid P31 outcomes')
    return rows


def prepare_cohort(a):
    audit=a.audit_dir.resolve(); manifest=audit/'P31_cohort.json'
    report=json.loads((audit/'audit.json').read_text())
    if not report.get('local_target_values_equal_arapheno'):
        raise ValueError('Complete scripts/audit_arabidopsis_nutrients.py first')
    source=audit/'source_P31_training.csv';target=audit/'target_P31.csv'
    sr=read_values(source,'IID');tr=read_values(target,'sample')
    with (a.genomewide/'chr1/samples.csv').open() as f:roles=list(csv.DictReader(f))
    reference={r['sample'] for r in roles if r['role']=='reference'}
    imputed={r['sample'] for r in roles if r['role']=='target'}
    cohort=dict(trait='P31',source_phenotypes=str(source),target_phenotypes=str(target),
        source_sha256=checksum(source),target_sha256=checksum(target),
        train_ids=sorted(r['IID'] for r in sr),target_ids=sorted(r['sample'] for r in tr),
        source_phenotype_id=273,target_phenotype_id=65,
        phenotype_note='Leaf phosphorus concentration. Source accession means of AraPheno 273 replicates; Atwell P31 (AraPheno 65) external outcomes. Original concentration units retained; exact physical units and study independence require provenance review.',
        limitations=report['limits'][:6],audit_sha256=checksum(audit/'audit.json'))
    validate_cohort(cohort)
    fam_ids=[r.split()[1] for r in a.fam.read_text().splitlines()]
    source_cohort(cohort,fam_ids,reference,imputed,{r['IID']:float(r['P31']) for r in sr})
    expected=report['recommended_candidate']
    if len(sr)!=expected['source_training_accessions'] or len(tr)!=expected['target_accessions']:
        raise ValueError('Cohort counts differ from phenotype audit')
    if manifest.exists() and json.loads(manifest.read_text())!=cohort:
        raise ValueError('Frozen cohort changed; use a new audit directory and selection output')
    manifest.write_text(json.dumps(cohort,indent=2)+'\n')
    print(f'Prepared {len(sr)} source / {len(tr)} target P31 accessions. No GWAS or models run.')
    print('Manifest:',manifest)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['prepare','select','export','check-tools'])
    p.add_argument('--audit-dir',type=Path,default=BASE/'phosphorus-phenotype-audit')
    p.add_argument('--genomewide',type=Path,default=BASE/'atpoly-genomewide-imputation')
    p.add_argument('--fam',type=Path,default=BASE/'arabidopsis_1001.fam')
    p.add_argument('--selection-dir',type=Path,default=BASE/'atpoly-p31-ld-gwas-comparison')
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
            manifest=a.audit_dir.resolve()/'P31_cohort.json'
            if not manifest.exists():p.error('First run: python scripts/arabidopsis_phosphorus.py prepare')
            cohort=load_cohort(manifest)
            command.extend(['--cohort',str(manifest),'--source-phenotypes',cohort['source_phenotypes'],
                '--output',str(a.selection_dir.resolve()),'--genomewide',str(a.genomewide.resolve()),
                '--threads',str(a.threads),'--block-size',str(a.block_size)])
    else:
        cfg=json.loads((a.selection_dir/'settings.json').read_text())
        if cfg.get('trait')!='P31' or not cfg.get('cohort'):p.error('Expected P31 selection output')
        command=[sys.executable,str(SCRIPTS/'export_arabidopsis_ld_gwas_panels.py'),
            '--selection-dir',str(a.selection_dir.resolve())]
    subprocess.run(command,check=True)


if __name__=='__main__':main()
