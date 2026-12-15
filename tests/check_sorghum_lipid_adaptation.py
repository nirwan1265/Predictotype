"""Synthetic algebra and optional end-to-end additive-score pilot check."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import sorghum_lipid_adaptation as m
from sap_lipid_validation import decode,bed_info


def checks():
    rng=np.random.default_rng(33);Z=rng.normal(size=(20,80));F=Z@Z.T/80
    inv,rank=m.pinv_psd(F);assert rank==20
    np.testing.assert_allclose(inv@F,np.eye(20),atol=1e-10)
    A=F[12:,:12]@np.linalg.inv(F[:12,:12]);cond=F[12:,12:]-A@F[:12,12:]
    assert np.linalg.eigvalsh(cond).min()>0
    try:m.pinv_psd(np.diag([1.,-1.]))
    except ValueError:pass
    else:raise AssertionError('Non-PSD covariance accepted')
    np.testing.assert_allclose(m.bh([.01,.02,.8],3),[.03,.03,.8])
    with tempfile.TemporaryDirectory() as d:
        d=Path(d);G=np.array([[2,1,0,np.nan,2],[0,0,1,2,np.nan]],float)
        m.pack_bed(G,d/'x.bed')
        (d/'x.fam').write_text(''.join(f'{i} {i} 0 0 0 -9\n' for i in range(5)))
        (d/'x.bim').write_text('1 a 0 10 A C\n1 b 0 20 A C\n')
        ff,mm,raw=bed_info(d/'x');np.testing.assert_equal(decode(raw,5),G)


def integration(rscript,extended=False):
    repo=Path(__file__).resolve().parents[1];rng=np.random.default_rng(83)
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);g=root/'genotypes';g.mkdir();(root/'outcomes').mkdir();(root/'code/scripts').mkdir(parents=True)
        import shutil
        shutil.copy2(repo/'scripts/sorghum_lipid_gwas.R',root/'code/scripts/sorghum_lipid_gwas.R')
        n=60;nt=80;M=240;freq=rng.uniform(.15,.85,M)
        S=rng.binomial(2,freq[:,None],size=(M,n));T=rng.binomial(2,freq[:,None],size=(M,nt))
        roles=np.array([0]*160+[1]*80);W=np.zeros((4,nt))
        for j in range(4):W[j,j*20:(j+1)*20]=1/20
        for name,value in [('source',S),('target',T),('roles',roles),('group_weights',W)]:np.save(g/(name+'.npy'),value)
        markers=[dict(marker=f'Chr01:{i+1}:A:C',chromosome='Chr01',position=i+1,ref='A',alt='C') for i in range(M)]
        m.table(g/'markers.csv',markers);m.atomic(g/'source_ids.json',[f'S{i}' for i in range(n)]);m.atomic(g/'excluded_target_ids.json',[])
        m.atomic(root/'target_ids.json',[f'T{i}' for i in range(nt)]);m.atomic(g/'complete.json',dict(files={}))
        m.table(g/'groups.csv',[dict(country=str(j),n_accessions=20,n_sites=20,BIO01=10+j*3,BIO06=-2+j*4) for j in range(4)])
        y=6+S[170]*.2+S[190]*.1+rng.normal(0,.15,n)
        m.table(root/'CTL_phenotypes.csv',[dict(sample=f'S{i}',Sum_FA=float(y[i])) for i in range(n)])
        m.table(root/'tasks.csv',[dict(task=1,condition='CTL',trait='Sum_FA',primary_priority=True)])
        # Deliberately smaller null and permissive discovery threshold for this
        # synthetic plumbing check; these values never enter the real manifest.
        controls=dict(seed=123,p_threshold=.2,svd_relative_tolerance=1e-6,min_score_loci=1,
                      null_replicates=59,validation_replicates=40,matched_replicates=59)
        m.atomic(root/'manifest.json',dict(frozen={},stamps=[],controls=controls))
        m.condition(SimpleNamespace(root=root,condition='CTL'))
        if extended:
            from sorghum_lipid_moisture_ratios import log_intensity,ENVIRONMENTS,UNITS
            cache=root/'CTL';design=m.read(cache/'design.json')
            groups=m.rows(g/'groups.csv')
            for j,z in enumerate(groups):z.update(aridity_index=.1+j*.2,BIO17=10+j*20,BIO12=200+j*100)
            m.table(root/'climate_groups.csv',groups)
            C=np.linalg.qr(np.ones((4,1)),mode='complete')[0][:,1:].T
            values=C@np.array([[float(z[k]) for k in ENVIRONMENTS] for z in groups])
            m.matrix(cache/'contrast_environment.f64',values)
            zpc=6+S[175]*.2+rng.normal(0,.1,n);zpe=5+S[190]*.1+rng.normal(0,.1,n)
            m.table(cache/'phenotypes.csv',[dict(sample=f'S{i}',Sum_FA=float(y[i]),
                Ratio_PC__PE=log_intensity(zpc[i])-log_intensity(zpe[i])) for i in range(n)])
            design.update(environment_names=ENVIRONMENTS,environment_units=UNITS)
            for name in ('phenotypes.csv','contrast_environment.f64'):design['files'][name]=m.sha(cache/name)
            m.atomic(cache/'design.json',design)
            m.table(root/'tasks.csv',[dict(task=1,condition='CTL',trait='Ratio_PC__PE',primary_priority=False)])
        subprocess.run([rscript,'--vanilla',str(repo/'scripts/sorghum_lipid_adaptation.R'),str(root),'1'],check=True)
        tests=m.rows(root/'outcomes/1/tests.csv');assert len(tests)==(7 if extended else 4)
        assert all(r['status']=='ok' and 0<float(r['pipeline_empirical_p'])<=1 for r in tests)
        assert len(m.rows(root/'outcomes/1/target_additive_scores.csv'))==nt
        c=m.read(root/'outcomes/1/complete.json')
        for name,h in c['files'].items():assert m.sha(root/'outcomes/1'/name)==h
        if extended:
            assert {r['test'] for r in tests}=={'ordinary_qx','conditional_qx_extension',*ENVIRONMENTS}
            assert all(r['conditional_gls_slope_per_C']=='NA' for r in tests if r['test'] in ('aridity_index','BIO17','BIO12'))
            draw=m.read(root/'outcomes/1/contrast_draws.json')
            values=np.fromfile(root/'outcomes/1/conditional_draw_contrasts.f64',dtype='<f8').reshape(draw['draws'],draw['contrasts'])
            assert np.isfinite(values).all() and len(m.rows(root/'outcomes/1/contrast_draw_index.csv'))==draw['draws']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--rscript');a=p.parse_args();checks()
    if a.rscript:integration(a.rscript)
    print('PSD conditioning, BED allele orientation, multiple-testing correction and requested synthetic integration passed.')
