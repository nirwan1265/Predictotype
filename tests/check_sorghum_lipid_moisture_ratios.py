"""Test ratio units and multi-exposure neutral-score integration on fake data."""
import argparse
import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from sorghum_lipid_moisture_ratios import log_intensity,RATIOS
from check_sorghum_lipid_adaptation import integration
import sorghum_lipid_adaptation as core
import sorghum_lipid_moisture_ratios as extension

def checks():
    assert len(RATIOS)==5 and len({frozenset(z) for z in RATIOS})==5
    a=log_intensity(math.log10(11))-log_intensity(math.log10(3))
    np.testing.assert_allclose(a,math.log10(10/2))
    b=log_intensity(math.log10(71))-log_intensity(math.log10(15))
    np.testing.assert_allclose(a,b)
    for bad in (0,-1,float('nan')):
        try:log_intensity(bad)
        except ValueError:pass
        else:raise AssertionError('Invalid denominator intensity accepted')

def freeze_check():
    rng=np.random.default_rng(91)
    with tempfile.TemporaryDirectory() as tmp:
        project=Path(tmp);parent=project/'lipid-adaptation-v1';g=parent/'genotypes';g.mkdir(parents=True)
        n=60;nt=80;M=240;freq=rng.uniform(.15,.85,M)
        S=rng.binomial(2,freq[:,None],size=(M,n));T=rng.binomial(2,freq[:,None],size=(M,nt));W=np.zeros((4,nt))
        for j in range(4):W[j,j*20:(j+1)*20]=1/20
        for name,value in [('source',S),('target',T),('roles',np.array([0]*160+[1]*80)),('group_weights',W)]:np.save(g/(name+'.npy'),value)
        core.table(g/'markers.csv',[dict(marker=f'Chr01:{i}:A:C',chromosome='Chr01',position=i,ref='A',alt='C') for i in range(M)])
        core.atomic(g/'source_ids.json',[f'S{i}' for i in range(n)]);core.atomic(g/'excluded_target_ids.json',[])
        core.atomic(g/'complete.json',dict(files={}));core.atomic(parent/'target_ids.json',[f'T{i}' for i in range(nt)])
        core.table(g/'groups.csv',[dict(country=f'C{j}',n_accessions=20,n_sites=20,BIO01=10+j*3,BIO06=-2+j*4) for j in range(4)])
        environment=[]
        for i in range(nt):
            j=i//20
            environment.append(dict(sample=f'T{i}',country=f'C{j}',longitude=10+i*.01,latitude=20,
                BIO01=10+j*3,BIO06=-2+j*4,aridity_index=.1+j*.2,BIO17=10+j*20,BIO12=200+j*100))
        core.table(project/'environment.csv',environment)
        classes=['AEG','Cer','DG','DGDG','FA','GalCer','LPC','LPE','MG','MGDG','PA','PC','PE','PG','PS','SQDG','TG']
        tasks=[]
        for cond in ('CTL','LIN'):
            ph=[dict(sample=f'S{i}',**{'Sum_'+c:float(6+k*.1+S[k,i]*.1) for k,c in enumerate(classes)}) for i in range(n)]
            core.table(parent/f'{cond}_phenotypes.csv',ph)
            for c in classes:tasks.append(dict(task=len(tasks)+1,condition=cond,trait='Sum_'+c,primary_priority=False))
        core.table(parent/'tasks.csv',tasks)
        core.atomic(parent/'manifest.json',dict(frozen={},stamps=[],controls=dict(seed=123,p_threshold=.005,svd_relative_tolerance=1e-6,
            min_score_loci=5,null_replicates=59,validation_replicates=40,matched_replicates=59,primary_planned_tests=102),
            validation='synthetic',gwas_cache='synthetic',plink='/bin/true',limitations=[]))
        for c in ('CTL','LIN'):core.condition(SimpleNamespace(root=parent,condition=c))
        core.atomic(parent/'complete.json',dict(complete=True,outcomes=34,output_sha256={}))
        root=project/'extension';extension.freeze(SimpleNamespace(root=root,project=project,environment=project/'environment.csv'))
        manifest=core.checked(root);assert manifest['controls']['primary_planned_tests']==264
        assert len(core.rows(root/'tasks.csv'))==44 and len(core.rows(root/'ratio_catalog.csv'))==5
        original=core.rows(parent/'CTL/phenotypes.csv');new=core.rows(root/'CTL/phenotypes.csv')
        for old,current in zip(original,new):
            for k,v in old.items():assert current[k]==v
            np.testing.assert_allclose(float(current['Ratio_PC__PE']),log_intensity(old['Sum_PC'])-log_intensity(old['Sum_PE']))
        assert (root/'CTL/K.f64').is_symlink()
        # Exercise final-report integrity without fitting additional models.
        test_names=['ordinary_qx','conditional_qx_extension',*extension.ENVIRONMENTS]
        for task in core.rows(root/'tasks.csv'):
            d=root/'outcomes'/task['task'];d.mkdir()
            tests=[dict(condition=task['condition'],trait=task['trait'],test=name,status='ok',
                statistic=1,pipeline_empirical_p=.5,calibration_pass='TRUE',n_selected=5) for name in test_names]
            loci=[dict(marker=f'm{i}',beta=.1) for i in range(5)]
            core.table(d/'tests.csv',tests);core.table(d/'summary.csv',[dict(condition=task['condition'],trait=task['trait'])]);core.table(d/'score_loci.csv',loci)
            core.atomic(d/'complete.json',dict(manifest_sha256=core.sha(root/'manifest.json'),files={p.name:core.sha(p) for p in d.iterdir()}))
            if int(task['task'])<=34:
                old=parent/'outcomes'/task['task'];old.mkdir(parents=True)
                core.table(old/'tests.csv',tests[:4]);core.table(old/'score_loci.csv',loci)
        extension.report(SimpleNamespace(root=root))
        assert core.read(root/'complete.json')['original_sums_verified']==34
        assert core.read(root/'complete.json')['planned_primary_tests']==264
        # A compatibility failure must never leave a successful final marker.
        (root/'complete.json').unlink()
        old=parent/'outcomes/1/tests.csv';changed=core.rows(old);changed[0]['statistic']=2;core.table(old,changed)
        try:extension.report(SimpleNamespace(root=root))
        except ValueError:pass
        else:raise AssertionError('Changed original result accepted')
        assert not (root/'complete.json').exists() and (root/'base_report_checkpoint.json').exists()

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--rscript');a=p.parse_args();checks();freeze_check()
    if a.rscript:integration(a.rscript,extended=True)
    print('Exact intensity log-ratios, scale invariance, unique orientations and multi-exposure integration passed.')
