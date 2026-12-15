"""Extend the frozen lipid-score pilot with moisture exposures and five ratios.

Genotypes, geographic groups and covariance caches are reused unchanged.
Ratios are fitted from measured SAP intensities, never ratios of target scores.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import numpy as np
from sorghum_lipid_adaptation import read,rows,sha,stamp,table,atomic,matrix,bh,checked

BASE=Path('/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1')
RATIOS=[('DGDG','MGDG'),('LPC','PC'),('PA','PC'),('DG','PC'),('PC','PE')]
ENVIRONMENTS=['BIO01','BIO06','aridity_index','BIO17','BIO12']
UNITS=['degree_C','degree_C','dimensionless_P_over_ET0','mm','mm']


def log_intensity(z):
    z=float(z)
    if not math.isfinite(z) or z<=0:raise ValueError('Ratios require strictly positive back-transformed intensity')
    return z+math.log(-math.expm1(-z*math.log(10)))/math.log(10)


def audit_inputs(a):
    if a.output.exists():raise FileExistsError('Preserve the previous exposure audit')
    target=read(a.targets);base={r['sample']:r for r in rows(a.temperature)}
    def index(path,key):
        with path.open(encoding='utf-8-sig',newline='') as f:rr=list(csv.DictReader(f))
        d={r[key]:r for r in rr}
        if len(d)!=len(rr):raise ValueError('Duplicate exposure IDs in '+str(path))
        return d
    aridity=index(a.landadapt/'data/Aridity/sorghum_aridity_values.csv','Lines')
    climate=index(a.landadapt/'data/WorldClim/worldclim_sorghum_BIO_PCA.csv','Lines')
    result=[]
    for s in target:
        e=base[s];ai=aridity[s];cc=climate[s]
        for other in (ai,cc):
            if abs(float(other['Long'])-float(e['longitude']))>1e-6 or abs(float(other['Lat'])-float(e['latitude']))>1e-6:
                raise ValueError('Exposure coordinate mismatch '+s)
        raw=float(ai['aridity_index_raw']);value=float(ai['aridity_index'])
        if raw<=0 or not math.isfinite(value) or abs(raw/10000-value)>1e-10:raise ValueError('Invalid aridity scaling or nodata')
        entry=dict(e,aridity_index=value,BIO17=float(cc['BIO17']),BIO12=float(cc['BIO12']))
        if any(not math.isfinite(float(entry[k])) for k in ENVIRONMENTS):raise ValueError('Missing climate exposure '+s)
        if min(entry['BIO17'],entry['BIO12'])<0:raise ValueError('Negative precipitation')
        if entry['BIO17']>entry['BIO12']+1e-6:raise ValueError('Dry-quarter precipitation exceeds annual total')
        for k in ('BIO01','BIO06'):
            if abs(float(entry[k])-float(cc[k]))>1e-8:raise ValueError('Existing temperature changed')
        result.append(entry)
    if len(result)!=1435 or len({r['sample'] for r in result})!=1435:raise ValueError('Unexpected target cohort')
    a.output.mkdir(parents=True);table(a.output/'environment.csv',result)
    values=np.array([[float(r[k]) for k in ENVIRONMENTS] for r in result]);cor=np.corrcoef(values.T)
    table(a.output/'exposure_correlations.csv',[dict(exposure_1=u,exposure_2=v,correlation=float(cor[i,j])) for i,u in enumerate(ENVIRONMENTS) for j,v in enumerate(ENVIRONMENTS) if j>i])
    paths=[a.targets,a.temperature,a.landadapt/'data/Aridity/sorghum_aridity_values.csv',a.landadapt/'data/WorldClim/worldclim_sorghum_BIO_PCA.csv']
    atomic(a.output/'audit.json',dict(targets=len(result),coordinate_mismatches=0,missing_exposures=0,
        environments=ENVIRONMENTS,units=UNITS,aridity_scaling='stored raw / 10000; zero invalid, not used as a true zero',
        exposure_ranges={k:[float(values[:,i].min()),float(values[:,i].max())] for i,k in enumerate(ENVIRONMENTS)},
        files={str(p):sha(p) for p in paths},environment_sha256=sha(a.output/'environment.csv'),lipid_associations_tested=False))
    print((a.output/'audit.json').read_text())


def freeze(a):
    if a.root.exists():raise FileExistsError('Use a fresh extension root')
    parent=a.project/'lipid-adaptation-v1';done=read(parent/'complete.json');old=checked(parent)
    if not done['complete'] or done['outcomes']!=34:raise ValueError('Original score pilot is incomplete')
    for name,digest in done['output_sha256'].items():
        if sha(parent/name)!=digest:raise ValueError('Original report changed')
    a.root.mkdir();(a.root/'code/scripts').mkdir(parents=True);(a.root/'outcomes').mkdir();(a.root/'resources').mkdir()
    repo=Path(__file__).resolve().parents[1]
    names=['scripts/sorghum_lipid_moisture_ratios.py','scripts/sorghum_lipid_adaptation.py','scripts/sorghum_lipid_adaptation.R',
           'scripts/sorghum_lipid_gwas.R','scripts/slurm/sorghum_lipid_moisture_ratios.sbatch',
           'tests/check_sorghum_lipid_moisture_ratios.py','tests/check_sorghum_lipid_adaptation.py','tests/check_sorghum_lipid_adaptation.R']
    for name in names:
        dest=a.root/'code'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,dest)
    shutil.copy2(a.environment,a.root/'environment.csv');shutil.copy2(parent/'target_ids.json',a.root/'target_ids.json')
    (a.root/'genotypes').symlink_to(parent/'genotypes',target_is_directory=True)
    environment={r['sample']:r for r in rows(a.root/'environment.csv')};target=read(a.root/'target_ids.json')
    if set(environment)!=set(target):raise ValueError('Exposure target IDs differ')
    W=np.load(parent/'genotypes/group_weights.npy');groups=rows(parent/'genotypes/groups.csv')
    new_groups=[]
    for i,g in enumerate(groups):
        indices=np.where(W[i]>0)[0];sites={}
        for j in indices:
            e=environment[target[j]]
            if e['country']!=g['country']:raise ValueError('Group membership changed')
            sites.setdefault((e['longitude'],e['latitude']),[]).append(j)
        expected=np.zeros(len(target))
        for members in sites.values():
            expected[members]=1/(len(sites)*len(members))
            for key in ENVIRONMENTS:
                vals=[float(environment[target[j]][key]) for j in members]
                if max(vals)-min(vals)>1e-5:raise ValueError('Exposure differs at repeated coordinates')
        if not np.allclose(expected,W[i],atol=1e-12):raise ValueError('Site weighting changed')
        entry=dict(g,**{key:float(sum(W[i,j]*float(environment[target[j]][key]) for j in indices)) for key in ENVIRONMENTS})
        for key in ('BIO01','BIO06'):
            if abs(entry[key]-float(g[key]))>1e-10:raise ValueError('Original group temperature changed')
        new_groups.append(entry)
    table(a.root/'climate_groups.csv',new_groups)
    C=np.linalg.qr(np.ones((len(groups),1)),mode='complete')[0][:,1:].T
    exposures=C@np.array([[g[k] for k in ENVIRONMENTS] for g in new_groups])
    linked=[]
    for cond in ('CTL','LIN'):
        cache=a.root/cond;cache.mkdir();d=read(parent/cond/'design.json')
        for name,digest in d['files'].items():
            src=parent/cond/name
            if sha(src)!=digest:raise ValueError('Original condition cache changed '+name)
            if name=='phenotypes.csv':continue
            (cache/name).symlink_to(src);linked.append(stamp(src))
        ph=rows(parent/cond/'phenotypes.csv')
        for r in ph:
            for num,den in RATIOS:r[f'Ratio_{num}__{den}']=log_intensity(r['Sum_'+num])-log_intensity(r['Sum_'+den])
        table(cache/'phenotypes.csv',ph);table(a.root/f'{cond}_phenotypes.csv',ph)
        original=np.fromfile(parent/cond/'contrast_temperature.f64',dtype='<f8').reshape((d['contrasts'],2),order='F')
        if not np.allclose(exposures[:,:2],original,atol=1e-10):raise ValueError('Original temperature contrasts changed')
        matrix(cache/'contrast_environment.f64',exposures)
        d['environment_names']=ENVIRONMENTS;d['environment_units']=UNITS
        d['files']={p.name:sha(p) for p in cache.iterdir() if p.is_file()}
        atomic(cache/'design.json',d)
    tasks=rows(parent/'tasks.csv')
    for r in tasks:r.update(kind='sum',numerator=r['trait'].removeprefix('Sum_'),denominator='')
    for cond in ('CTL','LIN'):
        for num,den in RATIOS:tasks.append(dict(task=len(tasks)+1,condition=cond,trait=f'Ratio_{num}__{den}',primary_priority=False,kind='ratio',numerator=num,denominator=den))
    if len(tasks)!=44:raise ValueError('Expected 34 sums and ten ratio outcomes')
    table(a.root/'tasks.csv',tasks)
    table(a.root/'ratio_catalog.csv',[dict(trait=f'Ratio_{num}__{den}',numerator=num,denominator=den,scale='log10((10^Sum_num-1)/(10^Sum_den-1))') for num,den in RATIOS])
    frozen={str(p.relative_to(a.root)):sha(p) for p in a.root.rglob('*') if p.is_file() and not p.is_symlink()}
    ctrl=dict(old['controls'],primary_planned_tests=264)
    atomic(a.root/'manifest.json',dict(frozen=frozen,stamps=linked,controls=ctrl,parent_root=str(parent),parent_manifest_sha256=sha(parent/'manifest.json'),
        validation=old['validation'],gwas_cache=old['gwas_cache'],plink=old['plink'],primary_tests=['conditional_qx_extension',*ENVIRONMENTS],
        moisture_tests=['aridity_index','BIO17','BIO12'],moisture_planned_tests=132,
        environment_names=ENVIRONMENTS,environment_units=UNITS,
        outcome_design='34 original sum task IDs/seeds preserved; ten directly fitted measured-intensity log-ratios appended',
        repeated_fit_reason='Original runs did not save neutral contrast vectors; regenerate identical sum null draws to evaluate new exposures, not a nine-model benchmark',
        interpretation='Exploratory extension after temperature null results; comprehensive correction includes old temperature tests and new ratios/exposures',
        limitations=old['limitations']+['Ratio intensities are not calibrated molar ratios or enzyme flux measurements.',
            'Aridity, rainfall and temperature are correlated climatic proxies; univariate tests do not identify independent causal effects.']))
    print(json.dumps(dict(root=str(a.root),outcomes=44,ratios=RATIOS,primary_planned_tests=264,moisture_planned_tests=132),indent=2))


def report(a):
    from sorghum_lipid_adaptation import report as base_report
    # The final checkpoint is written only after extension-specific checks pass.
    a.completion_name='base_report_checkpoint.json'
    base_report(a);m=checked(a.root);results=rows(a.root/'all_tests.csv')
    moisture=[r for r in results if r['test'] in m['moisture_tests'] and r['status']=='ok']
    q=bh([float(r['pipeline_empirical_p']) for r in moisture],m['moisture_planned_tests']) if moisture else []
    for r,value in zip(moisture,q):r['q_bh_planned_moisture']=float(value)
    for r in results:r.setdefault('q_bh_planned_moisture','')
    # Guard against accidental changes to old sum statistics or source effects.
    parent=Path(m['parent_root']);compat=[]
    for t in rows(parent/'tasks.csv'):
        old_loci={r['marker']:float(r['beta']) for r in rows(parent/'outcomes'/t['task']/'score_loci.csv')}
        new_loci={r['marker']:float(r['beta']) for r in rows(a.root/'outcomes'/t['task']/'score_loci.csv')}
        if old_loci.keys()!=new_loci.keys():raise ValueError('Original sum score loci changed')
        if any(not np.isclose(value,new_loci[key],rtol=1e-5,atol=1e-7) for key,value in old_loci.items()):raise ValueError('Original source effects changed beyond numerical tolerance')
        old={r['test']:r for r in rows(parent/'outcomes'/t['task']/'tests.csv')}
        new={r['test']:r for r in results if r['condition']==t['condition'] and r['trait']==t['trait']}
        for name,r in old.items():
            for key in ('statistic','pipeline_empirical_p','n_selected'):
                if r[key]=='NA' and new[name][key]=='NA':continue
                if not np.isclose(float(r[key]),float(new[name][key]),rtol=1e-5,atol=1e-7):raise ValueError('Original sum result changed beyond numerical tolerance')
        compat.append(dict(task=t['task'],condition=t['condition'],trait=t['trait'],original_statistics_preserved=True))
    table(a.root/'all_tests.csv',results);table(a.root/'original_sum_compatibility.csv',compat)
    done=read(a.root/'base_report_checkpoint.json');done['output_sha256']['all_tests.csv']=sha(a.root/'all_tests.csv')
    done.update(primary_planned_tests=264,moisture_planned_tests=132,original_sums_verified=len(compat))
    atomic(a.root/'complete.json',done)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['audit-inputs','freeze','report'])
    p.add_argument('--root',type=Path);p.add_argument('--project',type=Path,default=BASE)
    p.add_argument('--environment',type=Path,default=BASE/'moisture-ratio-inputs/environment.csv')
    p.add_argument('--landadapt',type=Path,default=Path.home()/'Documents/Github/Landadapt')
    p.add_argument('--targets',type=Path,default=Path('result/sorghum_lipid_gwas/gwas/sample_ids.json'))
    p.add_argument('--temperature',type=Path,default=Path('sorghum-lipids-work/temperature-audit-v1/matched_environment.csv'))
    p.add_argument('--output',type=Path,default=Path('sorghum-lipids-work/moisture-ratio-inputs-v1'))
    a=p.parse_args()
    {'audit-inputs':audit_inputs,'freeze':freeze,'report':report}[a.action](a)
