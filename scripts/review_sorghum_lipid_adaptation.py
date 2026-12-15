"""Verify Qx/temperature outputs and independently recompute primary statistics.

No model fitting, gene selection or additional association tests are performed.
Individual source/target scores stay in the private run directory.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np


def rows(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))


def read(p):return json.loads(Path(p).read_text())


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def table(p,data,fields=None):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)


def check(a,b,what):
    b=np.nan if str(b) in ('NA','NaN','') else float(b)
    if not np.isclose(a,b,rtol=2e-8,atol=1e-9,equal_nan=True):raise ValueError(f'{what}: {a} != {b}')


def bh(p,n):
    p=np.array(p);order=np.argsort(p);q=np.minimum.accumulate((p[order]*n/np.arange(1,len(p)+1))[::-1])[::-1]
    result=np.empty(len(p));result[order]=np.minimum(1,q);return result


def main(a):
    root=a.root;m=read(root/'manifest.json');ctrl=m['controls'];tasks=rows(root/'tasks.csv')
    environments=m.get('environment_names',['BIO01','BIO06'])
    planned=ctrl['primary_planned_tests'];ncal=ctrl['null_replicates'];nvalidation=ctrl['validation_replicates']
    target=read(root/'target_ids.json');env={r['sample']:r for r in rows(root/'environment.csv')}
    assert len(target)==1435 and len(set(target))==1435 and set(target)==set(env)
    for name,d in m['frozen'].items():
        p=root/name
        if p.is_file():assert sha(p)==d, 'Changed frozen input '+name
    caches={}
    for cond in ('CTL','LIN'):
        d=read(root/cond/'design.json');k=d['contrasts'];M=d['n_markers']
        def get(name,shape):
            p=root/cond/(name+'.f64');assert sha(p)==d['files'][p.name]
            return np.fromfile(p,dtype='<f8').reshape(shape,order='F')
        caches[cond]=dict(d=d,markers=rows(root/cond/'markers.csv'),
            Du=get('ordinary_design',(k,M)),Dc=get('conditional_design',(k,M)),
            Iu=get('ordinary_inverse',(k,k)),Ic=get('conditional_inverse',(k,k)),
            temp=get('contrast_environment' if 'environment_names' in d else 'contrast_temperature',(k,len(environments))),vf=get('variance_factors',(M,)))
        for name in ('Iu','Ic'):
            A=caches[cond][name];assert np.linalg.eigvalsh((A+A.T)/2).min()>0
    out=[];summaries=[];missing=[];verified_files=0
    for task in tasks:
        folder=root/'outcomes'/task['task']
        if not (folder/'complete.json').exists():missing.append(task);continue
        done=read(folder/'complete.json');assert done['manifest_sha256']==sha(root/'manifest.json')
        for name,digest in done['files'].items():assert sha(folder/name)==digest;verified_files+=1
        tests=rows(folder/'tests.csv');summary=rows(folder/'summary.csv')[0];assert len(tests)==len(environments)+2
        c=caches[task['condition']];d=c['d'];weights={r['marker']:float(r['beta']) for r in rows(folder/'score_loci.csv')}
        b=np.array([weights.get(r['marker'],0.) for r in c['markers']]);assert int(np.count_nonzero(b))==int(summary['n_selected'])
        v=float(np.sum(c['vf']*b*b));check(v,summary['score_variance_factor'],'Score variance factor')
        Zu=c['Du']@b;Zc=c['Dc']@b
        expected=dict(ordinary_qx=float(Zu@c['Iu']@Zu/v) if v>0 else 0,
            conditional_qx_extension=float(Zc@c['Ic']@Zc/v) if v>0 else 0)
        for j,name in enumerate(environments):
            x=c['temp'][:,j];info=float(x@c['Ic']@x);num=float(x@c['Ic']@Zc)
            expected[name]=(num*num/info/v) if v>0 else 0
        nulls=rows(folder/'neutral_statistics.csv')
        for r in tests:
            assert (r['condition'],r['trait'])==(task['condition'],task['trait'])
            name=r['test'];ns=[z for z in nulls if z['test']==name]
            calibration=np.array([float(z['statistic']) for z in ns if z['role']=='calibration'])
            validation=np.array([float(z['statistic']) for z in ns if z['role']=='validation'])
            assert len(calibration)==ncal and len(validation)==nvalidation
            if r['status']=='ok':
                check(expected[name],r['statistic'],'Recomputed '+name)
                p=(1+np.count_nonzero(calibration>=expected[name]))/(ncal+1)
                check(p,r['pipeline_empirical_p'],'Neutral empirical p')
                if name in environments:
                    j=environments.index(name);x=c['temp'][:,j];info=float(x@c['Ic']@x);num=float(x@c['Ic']@Zc)
                    check(num/info,r.get('conditional_gls_slope_per_unit',r['conditional_gls_slope_per_C']),'GLS slope')
                    check(num/np.sqrt(info*float(Zc@c['Ic']@Zc)),r['conditional_gls_correlation'],'GLS correlation')
            rejection=sum((1+np.count_nonzero(calibration>=z))/(ncal+1)<=.05 for z in validation)/nvalidation
            check(rejection,r['validation_null_rejection_rate'],'Held-out null rejection rate')
            usable=sum(int(z['n_selected'])>=ctrl['min_score_loci'] and float(z['variance_factor'])>1e-20 for z in ns if z['role']=='calibration')/ncal
            check(usable,r['usable_null_fraction'],'Usable null fraction')
            assert (r['calibration_pass']=='TRUE')==(rejection<=.1 and usable>=.8)
            r.setdefault('matched_locus_status','ok');r.setdefault('matched_locus_reason','')
            r['inference_eligible']=r['status']=='ok' and r['calibration_pass']=='TRUE'
            out.append(r)
        scores=rows(folder/'target_additive_scores.csv')
        assert len(scores)==1435 and [r['sample'] for r in scores]==target
        assert all(np.isfinite(float(r['additive_score'])) for r in scores)
        lookup={r['sample']:float(r['additive_score']) for r in scores}
        groups=rows(folder/'geographic_group_scores.csv')
        for g in groups:
            sites={}
            for r in scores:
                e=env[r['sample']]
                if e['country']==g['country'] and r['excluded_near_match']=='FALSE':
                    sites.setdefault((e['longitude'],e['latitude']),[]).append(lookup[r['sample']])
            check(float(np.mean([np.mean(v) for v in sites.values()])),g['additive_score'],'Site-weighted group score')
        summaries.append(summary)
    if missing and not a.allow_partial:raise ValueError('Incomplete outcomes: '+','.join(t['task'] for t in missing))
    primary=[r for r in out if r['test'] in m['primary_tests'] and r['status']=='ok']
    q=bh([float(r['pipeline_empirical_p']) for r in primary],planned)
    for r,value in zip(primary,q):r['q_bh_planned_primary']=float(value);r['p_bonferroni_planned_primary']=min(1,float(r['pipeline_empirical_p'])*planned)
    for r in out:r.setdefault('q_bh_planned_primary','');r.setdefault('p_bonferroni_planned_primary','')
    moisture=[r for r in out if r['test'] in m.get('moisture_tests',[]) and r['status']=='ok']
    if moisture:
        qm=bh([float(r['pipeline_empirical_p']) for r in moisture],m['moisture_planned_tests'])
        for r,value in zip(moisture,qm):r['q_bh_planned_moisture']=float(value)
        for r in out:r.setdefault('q_bh_planned_moisture','')
    a.output.mkdir(parents=True,exist_ok=True)
    if (root/'complete.json').exists():
        original=read(root/'complete.json');archive=a.output/'hpc_report';archive.mkdir(exist_ok=True)
        for name,digest in original['output_sha256'].items():
            assert sha(root/name)==digest
            shutil.copy2(root/name,archive/name)
        shutil.copy2(root/'complete.json',archive/'complete.json')
        original_tests={(r['condition'],r['trait'],r['test']):r for r in rows(root/'all_tests.csv')}
        for r in out:
            saved=original_tests[(r['condition'],r['trait'],r['test'])]
            for field in ('q_bh_planned_primary','q_bh_planned_moisture'):
                if r.get(field,'')!='':check(float(r[field]),saved[field],'Archived '+field)
    table(a.output/'all_tests.csv',out);table(a.output/'score_summary.csv',summaries)
    table(a.output/'nominal_primary_signals.csv',[r for r in primary if float(r['pipeline_empirical_p'])<.05],list(out[0]))
    if missing:table(a.output/'incomplete_outcomes.csv',missing)
    report=dict(verified=True,complete=not missing,completed_outcomes=len(summaries),expected_outcomes=len(tasks),verified_files=verified_files,
        primary_tests=len(primary),planned_primary_tests=planned,
        calibration_pass_primary=sum(r['inference_eligible'] for r in primary),
        nominal_primary_signals=sum(float(r['pipeline_empirical_p'])<.05 for r in primary),
        fdr_05_primary_signals=sum(float(r['q_bh_planned_primary'])<.05 and r['inference_eligible'] for r in primary),
        min_primary_fdr=min(map(float,q)),
        input_manifest_sha256=sha(root/'manifest.json'),
        scope='Checksums, score identities, site weighting, Qx/GLS quadratic forms, neutral empirical p-values, calibration flags and planned multiplicity independently verified',
        assumptions='Conditional Qx extension and geographic strata remain pilot modeling assumptions; calibration is finite and model-specific')
    if moisture:report.update(moisture_tests=len(moisture),planned_moisture_tests=m['moisture_planned_tests'],
        min_moisture_fdr=float(min(qm)),fdr_05_moisture_signals=sum(float(r['q_bh_planned_moisture'])<.05 and r['inference_eligible'] for r in moisture))
    (a.output/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    p.add_argument('--allow-partial',action='store_true');main(p.parse_args())
