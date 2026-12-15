"""Berg–Coop ordinary Qx and environmental tests, with a MAF-matched SNP null.

Sorghum adaptation: B-value and direct/imputed-call matching annotations are
unavailable; not an exact replication of the human-data ascertainment scheme.
No source conditioning, phenotype refitting or changes to previous runs.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from sorghum_lipid_adaptation import rows, read, sha, atomic, table, bh, stamp


def contrasts(groups):
    return np.linalg.qr(np.ones((groups,1)),mode='complete')[0][:,1:].T


def statistics(Z, variance, inverse, climate):
    if Z.ndim==1: Z=Z[:,None]
    total=np.sum(Z*(inverse@Z),axis=0)
    tests=[total/variance];corr=[]
    for x in climate.T:
        info=float(x@inverse@x)
        if info<=1e-20:raise ValueError('Constant climate contrast')
        numerator=x@inverse@Z
        tests.append(numerator**2/info/variance)
        corr.append(numerator/np.sqrt(info*total))
    return np.array(tests),np.array(corr)


def run(a):
    frozen=read(a.root/'manifest.json');parent=Path(frozen['parent'])
    assert sha(parent/'manifest.json')==frozen['parent_manifest_sha256']
    for old in frozen.get('genotype_stamps',[]):assert stamp(old['path'])==old
    if 'parent_completion_sha256' in frozen:assert sha(parent/'complete.json')==frozen['parent_completion_sha256']
    task=rows(parent/'tasks.csv')[a.task-1];assert int(task['task'])==a.task
    out=a.root/'outcomes'/str(a.task)
    if out.exists():raise FileExistsError('Preserve existing outcome')
    out.mkdir(parents=True)
    previous=parent/'outcomes'/str(a.task);done=read(previous/'complete.json')
    assert sha(previous/'score_loci.csv')==done['files']['score_loci.csv']
    g=parent/'genotypes';markers=rows(g/'markers.csv');lookup={x['marker']:i for i,x in enumerate(markers)}
    source=np.load(g/'source.npy',mmap_mode='r');target=np.load(g/'target.npy',mmap_mode='r')
    allids=read(g/'source_ids.json');ids=read(parent/task['condition']/'source_ids.json')
    S=np.asarray(source[:,[allids.index(s) for s in ids]],dtype=float)
    mu=np.nanmean(S,axis=1);freq=mu/2
    S=np.where(np.isfinite(S),S,mu[:,None]);T=np.where(np.isfinite(target),target,mu[:,None])
    W=np.load(frozen.get('group_weights_file',str(g/'group_weights.npy')));P=(T@W.T).T/2
    # Orient both observed effects and controls to the source minor allele.
    flip=freq>.5;P[:,flip]=1-P[:,flip];maf=np.minimum(freq,1-freq)
    center=P.mean(axis=0);h=center*(1-center)
    valid=(maf>=.01)&np.isfinite(h)&(h>1e-10)&(np.var(S,axis=1)>1e-12)
    selected=rows(previous/'score_loci.csv');idx=np.array([lookup[x['marker']] for x in selected],dtype=int)
    beta=np.array([float(x['beta']) for x in selected]);beta=np.where(flip[idx],-beta,beta)
    original_selected=len(idx)
    if frozen.get('drop_target_monomorphic_score_loci',False):
        keep=valid[idx];idx=idx[keep];beta=beta[keep]
    if len(idx)<5:
        atomic(out/'complete.json',dict(complete=True,status='insufficient_loci',n_selected=len(idx)));return
    if not valid[idx].all():raise ValueError('Observed score contains unusable matching sites')
    bins=np.minimum(24,np.floor((maf+1e-12)/.02).astype(int));pools={}
    for b in set(bins[idx]):
        pool=np.where(valid&(bins==b)&~np.isin(np.arange(len(markers)),idx))[0]
        need=np.count_nonzero(bins[idx]==b)
        if len(pool)<need:raise ValueError(f'MAF bin {b}: {need} needed, {len(pool)} available; no relaxed matching')
        pools[int(b)]=pool
    C=contrasts(len(P));D=2*C@(P-center)
    # The covariance background matches the observed score's MAF-bin profile.
    # Integrate over all eligible controls in each occupied bin, rather than
    # adding Monte Carlo noise from an arbitrary covariance subsample.
    F=np.zeros((len(P)-1,len(P)-1))
    for b,pool in pools.items():
        Z=C@((P[:,pool]-center[pool])/np.sqrt(h[pool]))
        F += (np.count_nonzero(bins[idx]==b)/len(idx))*(Z@Z.T/len(pool))
    eig=np.linalg.eigvalsh(F)
    if eig.min()<=eig.max()*1e-10:raise ValueError('Rank-deficient matched drift covariance')
    inverse=np.linalg.inv(F)
    m=read(parent/'manifest.json');names=frozen.get('environment_names',m['environment_names']);group=rows(frozen.get('environment_file',str(parent/'climate_groups.csv')))
    climate=C@np.array([[float(r[n]) for n in names] for r in group])
    observed,corr=statistics(D[:,idx]@beta,float(np.sum(4*h[idx]*beta**2)),inverse,climate)
    rng=np.random.default_rng(8123+a.task);draws=[]
    for first in range(0,a.replicates,256):
        count=min(256,a.replicates-first);at=np.empty((len(idx),count),dtype=int)
        for b,pool in pools.items():
            slots=np.where(bins[idx]==b)[0]
            for j in range(count):at[slots,j]=rng.choice(pool,len(slots),replace=False)
        Z=np.einsum('klb,l->kb',D[:,at],beta)
        variance=np.sum(4*h[at]*beta[:,None]**2,axis=0)
        stat,_=statistics(Z,variance,inverse,climate);draws.append(stat)
    null=np.concatenate(draws,axis=1);tests=[]
    for j,name in enumerate(['ordinary_qx']+names):
        tests.append(dict(condition=task['condition'],trait=task['trait'],test=name,status='ok',
            n_source=len(ids),groups=len(P),n_selected=len(idx),statistic=float(observed[j,0]),
            ordinary_gls_r='' if j==0 else float(corr[j-1,0]),
            matched_snp_empirical_p=float((1+np.count_nonzero(null[j]>=observed[j,0]))/(a.replicates+1)),
            replicates=a.replicates,matching='source minor allele frequency, 0.02 bins',
            missing_matching_factors='imputation status; background-selection B value',source_conditioning=False))
    table(out/'tests.csv',tests)
    np.savez_compressed(out/'null_statistics.npz',statistics=null,covariance=F,observed=observed)
    table(out/'matching_audit.csv',[dict(maf_bin=b,n_selected=int(np.count_nonzero(bins[idx]==b)),n_controls=len(pool)) for b,pool in pools.items()])
    atomic(out/'complete.json',dict(complete=True,status='ok',parent_score_loci_sha256=sha(previous/'score_loci.csv'),
        original_selected_loci=original_selected,dropped_unusable_target_loci=original_selected-len(idx),
        files={p.name:sha(p) for p in out.iterdir() if p.is_file()}))


def freeze(a):
    if a.root.exists():raise FileExistsError('Use a new run directory')
    parent=read(a.parent/'complete.json');assert parent['complete']
    assert len(rows(a.parent/'tasks.csv'))==44
    a.root.mkdir();(a.root/'outcomes').mkdir();(a.root/'code').mkdir()
    import shutil
    for name in ('sorghum_lipid_original_qx.py','sorghum_lipid_adaptation.py'):
        shutil.copy2(Path(__file__).parent/name,a.root/'code'/name)
    atomic(a.root/'manifest.json',dict(parent=str(a.parent.resolve()),parent_manifest_sha256=sha(a.parent/'manifest.json'),
        parent_completion_sha256=sha(a.parent/'complete.json'),replicates=a.replicates,seed=8123,outcomes=44,planned_tests=264,
        genotype_stamps=[stamp(a.parent/'genotypes'/name) for name in ('source.npy','target.npy','markers.csv','group_weights.npy','source_ids.json')],
        code_sha256={p.name:sha(p) for p in (a.root/'code').iterdir()},
        method='Ordinary Berg–Coop Qx and ordinary covariance-adjusted climate associations; MAF-matched empirical SNP null',
        phenotype='log10(sum of matched lipid-species SpATS fitted intensities + 1); source-derived log10 intensity ratios',
        limitations=['No verified direct/imputed status or B-value matching; MAF-only sorghum adaptation, not exact original ascertainment replication.',
          'Source loci use previous exploratory p<0.005 selection, not established genome-wide hits.',
          'Country strata are provisional; source structure may bias effects; previous source-conditioned sensitivity analysis retained.',
          'Reanalysis chosen after inspecting previous results; exploratory, not independent confirmation.']))


def report(a):
    m=read(a.root/'manifest.json');data=[];skips=[]
    for i in range(1,45):
        out=a.root/'outcomes'/str(i);c=read(out/'complete.json')
        assert c['complete']
        if c['status']!='ok':skips.append(dict(task=i,status=c['status']));continue
        for name,digest in c['files'].items():assert sha(out/name)==digest
        data+=rows(out/'tests.csv')
    for r,q in zip(data,bh([float(r['matched_snp_empirical_p']) for r in data],m['planned_tests'])):
        r['q_bh_planned_264']=float(q)
    table(a.root/'all_tests.csv',data)
    table(a.root/'skipped.csv',skips,['task','status'])
    atomic(a.root/'complete.json',dict(complete=True,outcomes=44,evaluated_tests=len(data),skipped_outcomes=len(skips),
        nominal=sum(float(r['matched_snp_empirical_p'])<.05 for r in data),fdr05=sum(r['q_bh_planned_264']<.05 for r in data),
        output_sha256=sha(a.root/'all_tests.csv'),method=m['method'],exact_original_matching=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['freeze','run','report'])
    p.add_argument('--root',type=Path,required=True);p.add_argument('--parent',type=Path)
    p.add_argument('--task',type=int);p.add_argument('--replicates',type=int,default=9999)
    a=p.parse_args()
    if a.action=='freeze':freeze(a)
    elif a.action=='run':
        assert a.replicates==read(a.root/'manifest.json')['replicates'];run(a)
    else:report(a)
