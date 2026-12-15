"""Prepare shared landrace MLM design and all lipid sum/pairwise log-ratio scans.

All outcomes are genotype-derived prediction scores, not measured target lipids.
"""
import argparse
from collections import Counter
import csv
import hashlib
import itertools
import json
from pathlib import Path
import shutil

import numpy as np

BASE=Path('/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1')
MODELS=('rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn')


def read(p):return json.loads(Path(p).read_text())


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def stamp(p):
    p=Path(p);s=p.stat();return dict(path=str(p.resolve()),bytes=s.st_size,mtime_ns=s.st_mtime_ns)


def rows(p):
    with Path(p).open() as f:return list(csv.DictReader(f))


def table(p,data):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)


def atomic(p,x):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');tmp.replace(p)


def log_intensity(z):
    z=np.asarray(z,dtype=float)
    if not np.isfinite(z).all() or np.any(z<=0):raise ValueError('True intensity log-ratios require finite, strictly positive predicted log10(intensity+1) values')
    return z+np.log(-np.expm1(-z*np.log(10)))/np.log(10)


def outcome_catalog(classes):
    sums=[dict(outcome='sum_'+c,kind='sum',numerator=c,denominator='',scale='predicted log10(class intensity + 1)') for c in classes]
    ratios=[dict(outcome='ratio_'+a+'__'+b,kind='ratio',numerator=a,denominator=b,scale='log10((10^zA - 1)/(10^zB - 1))') for a,b in itertools.combinations(classes,2)]
    return sums+ratios


def freeze(a):
    if a.root.exists():raise FileExistsError('Choose a fresh GWAS run')
    pred=a.project/'lipid-prediction-v1';status=read(pred/'prediction_status.json')
    if not status['complete'] or status['successful']!=306:raise ValueError('Lipid predictions are not complete')
    ids=read(pred/'target_samples.json')
    if len(ids)!=1435 or len(ids)!=len(set(ids)):raise ValueError('Unexpected target sample cohort')
    classes=sorted({r['trait'].removeprefix('Sum_') for r in rows(pred/'model_tasks.csv')})
    if len(classes)!=17:raise ValueError('Expected 17 matched classes')
    catalog=outcome_catalog(classes)
    if len(catalog)!=153:raise ValueError('Expected 17 sums and 136 unique ratios')
    a.root.mkdir();(a.root/'inputs').mkdir();(a.root/'code').mkdir();(a.root/'chromosomes').mkdir();(a.root/'batches').mkdir()
    table(a.root/'outcomes.csv',catalog);atomic(a.root/'sample_ids.json',ids)
    sources=[];phenotypes=[];tasks=[]
    for condition in ('CTL','LIN'):
        for model in MODELS:
            scores={}
            for cls in classes:
                path=pred/'results'/condition/('Sum_'+cls)/model/'predictions.csv';r=rows(path)
                lookup={x['sample']:float(x['predicted']) for x in r}
                if len(r)!=1435 or set(lookup)!=set(ids):raise ValueError('Prediction sample identities differ')
                scores[cls]=np.array([lookup[s] for s in ids]);log_intensity(scores[cls])
                if not (path.parent/'complete.rds').exists():raise ValueError('Prediction completion checkpoint missing')
                sources.append(dict(condition=condition,model=model,lipid_class=cls,path=str(path),sha256=sha(path)))
            converted={c:log_intensity(scores[c]) for c in classes}
            Y=np.column_stack([scores[r['numerator']] if r['kind']=='sum' else converted[r['numerator']]-converted[r['denominator']] for r in catalog])
            if not np.isfinite(Y).all():raise ValueError('Nonfinite ratio phenotype')
            dest=a.root/'inputs'/(condition+'_'+model+'.f64');Y.T.astype('<f8').tofile(dest)
            phenotypes.append(dict(condition=condition,model=model,file=dest.name,sha256=sha(dest)))
            for batch in range(9):tasks.append(dict(task=len(tasks)+1,condition=condition,model=model,batch=batch+1,first=batch*17+1,last=(batch+1)*17))
    table(a.root/'tasks.csv',tasks);table(a.root/'prediction_sources.csv',sources)
    panels=[]
    for condition in ('CTL','LIN'):
        for c in range(1,11):
            folder=pred/'panels'/condition/f'Chr{c:02d}';done=read(folder/'complete.json')
            for name in ('target.f32','markers.csv'):
                if sha(folder/name)!=done['output_sha256'][name]:raise ValueError('Prediction genotype export changed')
            panels.append(dict(condition=condition,chromosome=c,genotypes=stamp(folder/'target.f32'),markers=stamp(folder/'markers.csv')))
    scriptdir=Path(__file__).resolve().parent
    for name in ('sorghum_lipid_gwas.py','sorghum_lipid_gwas.R'):shutil.copy2(scriptdir/name,a.root/'code'/name)
    shutil.copy2(scriptdir/'slurm/sorghum_lipid_gwas.sbatch',a.root/'code/sorghum_lipid_gwas.sbatch')
    atomic(a.root/'manifest.json',dict(n=1435,classes=classes,outcomes=len(catalog),ratios=136,requested_scans=2754,batches=len(tasks),phenotypes=phenotypes,panels=panels,
        controls=dict(maf=.01,max_missing=.05,n_pcs=3,block_size=1024,min_sd_relative=1e-10),
        genotype_design='Union of CTL/LIN source-LD markers; target QC once; same panel/kinship/PCs for every scan',
        outcome_design='Sums retain predicted log10(I+1); each unordered class pair gives log10(I_A/I_B), stable exact inverse pseudocount transform',
        primary_correction='Bonferroni over retained markers times all 2754 requested scans, including skipped outcomes',
        secondary_correction='Within-scan BH FDR and within-scan Bonferroni, explicitly exploratory',
        interpretation='Exploratory genotype-derived-score GWAS; not independent measured-phenotype validation',
        frozen_files={str(p.relative_to(a.root)):sha(p) for p in [a.root/'outcomes.csv',a.root/'sample_ids.json',a.root/'tasks.csv',a.root/'prediction_sources.csv',*(a.root/'code').iterdir()]}))
    print(json.dumps(dict(root=str(a.root),sums=17,ratios=136,scans=2754,batches=162,all_ratio_inputs_positive=True),indent=2))


def checked(root):
    m=read(root/'manifest.json')
    for rel,digest in m['frozen_files'].items():
        if sha(root/rel)!=digest:raise ValueError('Frozen GWAS input changed: '+rel)
    return m


def target_qc(G,maf=.01,max_missing=.05):
    valid=np.isfinite(G);n=valid.sum(axis=1)
    means=np.divide(np.nansum(G,axis=1),n,out=np.full(G.shape[0],np.nan),where=n>0)
    variance=np.divide(np.nansum((G-means[:,None])**2,axis=1),n,out=np.zeros(G.shape[0]),where=n>0)
    freq=means/2;missing=1-valid.mean(axis=1)
    keep=(n>1)&(missing<=max_missing+1e-12)&(np.minimum(freq,1-freq)>=maf)&(variance>1e-12)
    return keep,means,freq,missing


def prepare(a):
    m=checked(a.root);out=a.root/'chromosomes'/str(a.chromosome)
    if out.exists():raise FileExistsError('Keep existing chromosome preparation')
    out.mkdir();datasets={}
    for spec in m['panels']:
        if spec['chromosome']!=a.chromosome:continue
        for field in ('genotypes','markers'):
            if stamp(spec[field]['path'])!=spec[field]:raise ValueError('Source genotype file changed')
        markers=rows(spec['markers']['path']);path=Path(spec['genotypes']['path'])
        if path.stat().st_size!=4*m['n']*len(markers):raise ValueError('Genotype export size mismatch')
        values=np.memmap(path,dtype='<f4',mode='r',shape=(len(markers),m['n']))
        lookup={r['marker']:i for i,r in enumerate(markers)}
        if len(lookup)!=len(markers):raise ValueError('Duplicate marker ID')
        datasets[spec['condition']]=(markers,lookup,values)
    left,li,L=datasets['CTL'];right,ri,R=datasets['LIN']
    byid={r['marker']:r for r in left+right};ordered=sorted(byid.values(),key=lambda r:int(r['position']))
    if len({int(r['position']) for r in ordered})!=len(ordered):raise ValueError('Conflicting alleles at the same coordinate')
    G=np.empty((len(ordered),m['n']),dtype='<f4')
    for i,r in enumerate(ordered):
        key=r['marker']
        if key in li and key in ri:
            if left[li[key]]!=right[ri[key]] or not np.array_equal(L[li[key]],R[ri[key]],equal_nan=True):raise ValueError('Overlapping CTL/LIN genotypes or alleles differ')
        G[i]=L[li[key]] if key in li else R[ri[key]]
    if np.isinf(G).any() or np.any((G[np.isfinite(G)]<0)|(G[np.isfinite(G)]>2)):raise ValueError('Invalid target dosages')
    keep,means,freq,missing=target_qc(G,m['controls']['maf'],m['controls']['max_missing'])
    table(out/'marker_qc.csv',[dict(marker=r['marker'],target_maf=float(min(f,1-f)) if np.isfinite(f) else '',missing=float(miss),kept=bool(k)) for r,f,miss,k in zip(ordered,freq,missing,keep)])
    retained=[r for r,k in zip(ordered,keep) if k]
    if not retained:raise ValueError('No target-QC markers retained')
    G=G[keep];mu=means[keep];freq=freq[keep]
    Z=np.where(np.isfinite(G),G,mu[:,None]).astype(float)-mu[:,None]
    np.save(out/'kinship_numerator.npy',Z.T@Z);den=float(np.sum(2*freq*(1-freq)))
    G.tofile(out/'genotypes.f32');table(out/'markers.csv',retained)
    atomic(out/'summary.json',dict(chromosome=a.chromosome,union_candidates=len(ordered),target_qc=len(retained),kinship_denominator=den))
    atomic(out/'prepared.json',dict(signature=sha(a.root/'manifest.json'),outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))
    print('Prepared chromosome',a.chromosome,'union',len(ordered),'target QC',len(retained))


def design(a):
    m=checked(a.root);K=np.zeros((m['n'],m['n']));den=0.;markers=[]
    for c in range(1,11):
        folder=a.root/'chromosomes'/str(c);done=read(folder/'prepared.json')
        if done['signature']!=sha(a.root/'manifest.json'):raise ValueError('Stale preparation')
        for name,digest in done['outputs'].items():
            if sha(folder/name)!=digest:raise ValueError('Prepared genotype output changed')
        K+=np.load(folder/'kinship_numerator.npy');den+=read(folder/'summary.json')['kinship_denominator'];markers.extend(rows(folder/'markers.csv'))
    if den<=0:raise ValueError('No kinship variance')
    K=(K+K.T)/(2*den);d,U=np.linalg.eigh(K)
    if d.min()<-1e-6:raise ValueError('Kinship not PSD')
    X=np.column_stack([np.ones(m['n']),U[:,-3:][:,::-1]])
    q=np.linalg.matrix_rank(X);Q=np.linalg.qr(X,mode='complete')[0][:,q:]
    residual=(Q.T@K@Q);residual=(residual+residual.T)/2
    eigenvalues,A=np.linalg.eigh(residual)
    if eigenvalues.min()<-1e-6:raise ValueError('Residual kinship not PSD')
    basis=Q@A;eigenvalues=np.maximum(eigenvalues,0)
    basis.T.astype('<f8').tofile(a.root/'basis.f64');eigenvalues.astype('<f8').tofile(a.root/'eigenvalues.f64')
    np.savez(a.root/'design.npz',K=K,X=X,U=basis,eigenvalues=eigenvalues)
    table(a.root/'markers.csv',markers)
    atomic(a.root/'design.json',dict(n=m['n'],q=int(q),rank=len(eigenvalues),markers=len(markers),requested_scans=m['requested_scans'],total_planned_tests=len(markers)*m['requested_scans'],
        method='REML P3D mixed model, shared residual eigensystem; F(1,n-q-1) marker tests',covariates=['intercept','PC1','PC2','PC3'],
        basis_sha256=sha(a.root/'basis.f64'),eigenvalues_sha256=sha(a.root/'eigenvalues.f64'),markers_sha256=sha(a.root/'markers.csv')))
    print('Shared design ready:',len(markers),'markers,',len(markers)*m['requested_scans'],'planned tests')


def rotate(a):
    m=checked(a.root);d=read(a.root/'design.json');folder=a.root/'chromosomes'/str(a.chromosome)
    if (folder/'rotation_complete.json').exists():raise FileExistsError('Rotation already complete')
    with np.load(a.root/'design.npz') as f:U=f['U']
    markers=rows(folder/'markers.csv');G=np.memmap(folder/'genotypes.f32',dtype='<f4',mode='r',shape=(len(markers),m['n']))
    with (folder/'projected.f64').open('wb') as dest,(folder/'norms.f64').open('wb') as norms:
        for start in range(0,len(markers),512):
            a0=G[start:start+512].astype(float);mu=np.nanmean(a0,axis=1);Z=np.where(np.isfinite(a0),a0,mu[:,None])-mu[:,None]
            (Z@U).astype('<f8').tofile(dest);np.sum(Z**2,axis=1).astype('<f8').tofile(norms)
    if (folder/'projected.f64').stat().st_size!=len(markers)*d['rank']*8:raise ValueError('Truncated rotated genotype cache')
    atomic(folder/'rotation_complete.json',dict(signature=sha(a.root/'manifest.json'),projected_sha256=sha(folder/'projected.f64'),norms_sha256=sha(folder/'norms.f64'),n_markers=len(markers)))
    print('Rotated chromosome',a.chromosome,len(markers),'markers')


def ready(a):
    m=checked(a.root);d=read(a.root/'design.json')
    for c in range(1,11):
        folder=a.root/'chromosomes'/str(c);r=read(folder/'rotation_complete.json')
        if r['signature']!=sha(a.root/'manifest.json'):raise ValueError('Stale rotation')
        if sha(folder/'projected.f64')!=r['projected_sha256'] or sha(folder/'norms.f64')!=r['norms_sha256']:raise ValueError('Rotated cache changed')
    for name,key in [('basis.f64','basis_sha256'),('eigenvalues.f64','eigenvalues_sha256'),('markers.csv','markers_sha256')]:
        if sha(a.root/name)!=d[key]:raise ValueError('Shared design changed')
    caches=[a.root/name for name in ('basis.f64','eigenvalues.f64','markers.csv')]
    caches += [a.root/'chromosomes'/str(c)/name for c in range(1,11) for name in ('projected.f64','norms.f64')]
    atomic(a.root/'ready.json',dict(signature=sha(a.root/'manifest.json'),design_sha256=sha(a.root/'design.json'),total_planned_tests=d['total_planned_tests'],
        cache_stamps={str(p.relative_to(a.root)):stamp(p) for p in caches}))
    print('All rotated caches verified; ready for 162 GWAS batches.')


def check_task(a):
    m=checked(a.root);ready=read(a.root/'ready.json')
    if ready['signature']!=sha(a.root/'manifest.json') or ready['design_sha256']!=sha(a.root/'design.json'):raise ValueError('Shared design signature changed')
    for rel,saved in ready['cache_stamps'].items():
        if stamp(a.root/rel)!=saved:raise ValueError('Rotated design cache changed')
    task=rows(a.root/'tasks.csv')[a.task-1]
    spec=next(r for r in m['phenotypes'] if r['condition']==task['condition'] and r['model']==task['model'])
    if sha(a.root/'inputs'/spec['file'])!=spec['sha256']:raise ValueError('Predicted outcome input changed')


def report(a):
    m=checked(a.root);summaries=[];missing=[]
    for t in rows(a.root/'tasks.csv'):
        folder=a.root/'batches'/t['task']
        if not (folder/'complete.json').exists():missing.append(t);continue
        done=read(folder/'complete.json')
        if done['manifest_md5']!=hashlib.md5((a.root/'manifest.json').read_bytes()).hexdigest():raise ValueError('Stale scan completion')
        if done['inventory_md5']!=hashlib.md5((folder/'output_inventory.csv').read_bytes()).hexdigest():raise ValueError('Scan inventory changed')
        for item in rows(folder/'output_inventory.csv'):
            path=folder/item['file'];h=hashlib.md5()
            if path.stat().st_size!=int(item['bytes']):raise ValueError('Scan output size changed')
            with path.open('rb') as f:
                for b in iter(lambda:f.read(1048576),b''):h.update(b)
            if h.hexdigest()!=item['md5']:raise ValueError('Scan output checksum changed')
        data=rows(folder/'scan_summary.csv')
        if len(data)!=17:raise ValueError('Incomplete outcome summaries')
        summaries.extend(data)
    if summaries:table(a.root/'gwas_summary.csv',summaries)
    if missing:table(a.root/'missing_batches.csv',missing)
    statuses=Counter(r['status'] for r in summaries)
    atomic(a.root/'gwas_status.json',dict(planned_scans=2754,recorded_scans=len(summaries),missing_batches=len(missing),statuses=dict(statuses),
        complete=not missing and len(summaries)==2754,interpretation=m['interpretation']))
    print((a.root/'gwas_status.json').read_text())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['freeze','prepare','design','rotate','ready','check-task','report']);p.add_argument('--root',type=Path,required=True)
    p.add_argument('--project',type=Path,default=BASE);p.add_argument('--chromosome',type=int);p.add_argument('--task',type=int)
    a=p.parse_args()
    if a.action in ('prepare','rotate') and a.chromosome not in range(1,11):p.error('Chromosome must be 1..10')
    if a.action=='check-task' and a.task not in range(1,163):p.error('Batch task must be 1..162')
    {'freeze':freeze,'prepare':prepare,'design':design,'rotate':rotate,'ready':ready,'check-task':check_task,'report':report}[a.action](a)
