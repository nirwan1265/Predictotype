"""Prepare regional source/target tables for external phenotype prediction.
No fitting. Train IDs come only from phenotyped imputation-reference accessions.
Select observed anchors plus untyped sites with Beagle DR2 >=0.8 (genotype-only).
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from arabidopsis_imputation_pilot import BASE, read_csv, table
from arabidopsis_trait_cohort import source_cohort, checksum


def phenotype_dict(rows,id_col,value_col):
    out={}
    for r in rows:
        s=r[id_col];v=float(r[value_col])
        if not np.isfinite(v) or v==-9:continue
        if s in out and out[s]!=v:raise ValueError('Conflicting duplicate phenotype '+s)
        out[s]=v
    return out


def prepare(a):
    run=a.imputation.resolve();out=a.output.resolve()
    if out.exists():raise ValueError('Use a new inputs directory')
    settings=json.loads((run/'settings.json').read_text())
    filtered=json.loads((Path(settings['filtered_pilot'])/'settings.json').read_text())
    audit=Path(filtered['audit']);source_info=json.loads((audit/'summary.json').read_text())
    data=Path(source_info['reference_directory'])
    # Guard against using different BED/BIM/FAM from those used for imputation.
    manifest=json.loads((run/'input_files.json').read_text())
    for r in manifest:
        f=Path(r['path'])
        if f.suffix in ('.bed','.bim','.fam'):
            if f.stat().st_size!=r['bytes'] or f.stat().st_mtime_ns!=r['mtime_ns']:
                raise ValueError('Source genotype files changed since imputation')
    roles=list(read_csv(run/'samples.csv'))
    reference={r['sample'] for r in roles if r['role']=='reference'}
    target_ids=sorted(r['sample'] for r in roles if r['role']=='target')
    if len(target_ids)!=len(set(target_ids)) or reference & set(target_ids):raise ValueError('Sample overlap or duplicates')
    trait=getattr(a,'trait','FT10')
    if settings.get('trait',trait)!=trait:raise ValueError('Requested trait differs from panel')
    selection=Path(settings['selection_directory']) if 'selection_directory' in settings else None
    sc=json.loads((selection/'settings.json').read_text()) if selection else {}
    cohort=sc.get('cohort')
    sy=phenotype_dict(read_csv(a.source_phenotypes),'IID',trait)
    if cohort:
        if trait!=cohort['trait'] or Path(cohort['source_phenotypes']).resolve()!=a.source_phenotypes.resolve():
            raise ValueError('Phenotype trait/source path differs from cohort')
        fam_ids=[r.split()[1] for r in (data/'arabidopsis_1001.fam').read_text().splitlines()]
        train_set,target_set=source_cohort(cohort,fam_ids,reference,target_ids,sy)
        if target_set!=set(target_ids):raise ValueError('Exported targets differ from cohort')
        train=sorted(train_set)
        target_file=Path(cohort['target_phenotypes'])
        if checksum(target_file)!=cohort['target_sha256']:raise ValueError('Target phenotype file changed since cohort preparation')
    else:
        if trait!='FT10':raise ValueError('Non-FT10 outcomes require a frozen cohort')
        train=sorted(reference & sy.keys())
        target_file=audit/'target_FT10.csv'
    ty=phenotype_dict(read_csv(target_file),'sample',trait)
    if cohort and trait in ('CL','BIO12','D13C','STOMATAL_DENSITY','STOMATAL_SIZE','RAFFINOSE_32C'):
        if set(ty)!=set(cohort['evaluation_ids']):raise ValueError('Measured target subset differs from cohort')
    elif set(target_ids)-ty.keys():raise ValueError('Missing phenotype matches')
    if len(train)<10:raise ValueError('Too few training phenotype matches')
    if set(train)&set(target_ids):raise ValueError('Train/test ID overlap')
    if selection:
        expected=phenotype_dict(read_csv(selection/'source_training_phenotypes.csv'),'sample',trait)
        if set(train)!=set(sc['train_ids']) or set(target_ids)!=set(sc['target_ids']) or any(sy[s]!=expected[s] for s in train):
            raise ValueError('Prediction samples/labels differ from selection training data')
        stamp=json.loads((run/'export_complete.json').read_text())
        for field,path in [('selected_sha256',selection/(settings['selection']+'.snps')),
                           ('selection_settings_sha256',selection/'settings.json')]:
            if hashlib.sha256(path.read_bytes()).hexdigest()!=stamp[field]:raise ValueError('Selection changed after panel export')
    variants=list(read_csv(run/'variants.csv'))
    quality={r['marker']:r for r in read_csv(run/'variant_quality.csv')}
    if len(quality)!=len(variants):raise ValueError('Quality/variant count mismatch')
    selected=[]
    for j,r in enumerate(variants):
        q=quality[r['marker']]
        if any(q[k]!=r[k] for k in ('chromosome','position','ref','alt','is_anchor')):
            raise ValueError('Quality metadata mismatch')
        dr2=float(q['beagle_estimated_dr2']) if q['beagle_estimated_dr2'] else np.nan
        if r['is_anchor']=='True' or (np.isfinite(dr2) and dr2>=a.min_dr2):selected.append(j)
    if len(selected)<2:raise ValueError('Too few selected SNPs')
    m=[variants[j] for j in selected];markers=[r['marker'] for r in m]
    if len(set(markers))!=len(markers):raise ValueError('Duplicate markers')
    with np.load(run/'imputed_dosages.npz',allow_pickle=False) as z:
        if list(z['markers'])!=[r['marker'] for r in variants]:raise ValueError('NPZ marker order mismatch')
        ids=list(z['samples'])
        if len(ids)!=len(set(ids)) or set(ids)!=set(target_ids):raise ValueError('NPZ samples mismatch')
        T=z['dosage'][np.array([ids.index(s) for s in target_ids])[:,None],np.array(selected)[None,:]]
    if not np.all(np.isfinite(T)) or np.any((T<0)|(T>2)):raise ValueError('Invalid target dosages')
    fam=[r.split() for r in (data/'arabidopsis_1001.fam').read_text().splitlines()];famids=[r[1] for r in fam]
    if len(set(famids))!=len(famids):raise ValueError('Duplicate source IDs')
    sample_rows=np.array([famids.index(s) for s in train])
    wanted={name:k for k,name in enumerate(markers)};columns=np.full(len(m),-1,dtype=np.int64);n_bim=0
    with (data/'arabidopsis_1001.bim').open() as f:
        for j,line in enumerate(f):
            c,name,cm,pos,a1,a2=line.split();n_bim+=1
            if name not in wanted:continue
            k=wanted[name];r=m[k]
            if columns[k]>=0 or (c,pos,a1,a2)!=(r['chromosome'],r['position'],r['alt'],r['ref']):
                raise ValueError('BIM/target allele or position mismatch')
            columns[k]=j
    if np.any(columns<0):raise ValueError('Source marker missing')
    stride=(len(fam)+3)//4
    if (data/'arabidopsis_1001.bed').stat().st_size!=3+stride*n_bim:raise ValueError('BED dimensions disagree')
    X=np.full((len(train),len(m)),-1,dtype=np.int8);decode=np.array([2,-1,1,0],dtype=np.int8)
    with (data/'arabidopsis_1001.bed').open('rb') as f:
        if f.read(3)!=bytes([108,27,1]):raise ValueError('Expected SNP-major BED')
        for k,j in enumerate(columns):
            f.seek(3+int(j)*stride);raw=f.read(stride)
            if len(raw)!=stride:raise ValueError('Truncated BED')
            X[:,k]=decode[(np.frombuffer(raw,dtype=np.uint8)[sample_rows//4]>>(2*(sample_rows%4)))&3]
    out.mkdir(parents=True)
    with (out/'genotypes.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['sample']+markers)
        for s,row in zip(train,X):w.writerow([s]+['NA' if v<0 else str(v) for v in row])
        for s,row in zip(target_ids,T):w.writerow([s]+[format(float(v),'.8g') for v in row])
    table(out/'phenotypes.csv',[{'sample':s,trait:sy[s],'role':'source_train'} for s in train]+
        [{'sample':s,trait:ty.get(s,'NA'),'role':'target_test'} for s in target_ids],['sample',trait,'role'])
    table(out/'map.csv',[dict(marker=r['marker'],chromosome=r['chromosome'],position=r['position'],
        counted_allele=r['alt']) for r in m],['marker','chromosome','position','counted_allele'])
    config=dict(trait=trait,evaluated_target_samples=len(set(target_ids)&set(ty)),imputation_directory=str(run),source_samples=len(train),target_samples=len(target_ids),
        markers_before_source_qc=len(m),min_estimated_dr2=a.min_dr2,
        observed_anchors=sum(r['is_anchor']=='True' for r in m),
        chromosome=settings['chromosome'],start=settings['start'],end=settings['end'],
        design=settings.get('scope','Regional')+' direct cross-study prediction; no target-label fitting or neural fine-tuning.',
        genotype_selection='Observed anchors plus imputed DR2 threshold: uses target genotype information, not target phenotypes.',
        phenotype_note=cohort['phenotype_note'] if cohort else 'Source FT10 first open flower; AtPoly FT10 first buds. Outcome scale differences may affect bias/RMSE.',
        limitations=[settings.get('coverage_note','Only 3 Mb, not a genome-wide comparison.'),
          'Imputation reference QC used all eligible reference genotypes, including unphenotyped lines.',
          'Exact IDs excluded; unresolved aliases and previously flagged target accessions remain.',
          'Estimated DR2 is not empirical genotype accuracy.'])
    (out/'settings.json').write_text(json.dumps(config,indent=2)+'\n')
    files=[run/'variants.csv',run/'variant_quality.csv',run/'imputed_dosages.npz',a.source_phenotypes,target_file]
    (out/'input_checksums.json').write_text(json.dumps([dict(file=str(p.resolve()),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files],indent=2)+'\n')
    print(json.dumps(config,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trait',default='FT10',choices=['FT10','P31','CL','BIO12','D13C','STOMATAL_DENSITY','STOMATAL_SIZE','RAFFINOSE_32C'])
    p.add_argument('--imputation',type=Path,default=BASE/'atpoly-regional-imputation-20261209-215053')
    p.add_argument('--source-phenotypes',type=Path,default=BASE/'1001-ft10-qc-ld-154987b92dd18/matched_FT10.csv')
    p.add_argument('--output',type=Path,required=True);p.add_argument('--min-dr2',type=float,default=.8)
    a=p.parse_args()
    if not 0<=a.min_dr2<=1:p.error('--min-dr2 must be in [0,1]')
    prepare(a)
