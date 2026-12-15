"""Tiny end-to-end cache/scan/output test with synthetic genotypes and scores."""
from pathlib import Path
import gzip
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import sorghum_lipid_gwas as m

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);(root/'inputs').mkdir();(root/'chromosomes').mkdir();(root/'batches').mkdir()
    n=60;rng=np.random.default_rng(33);panels=[]
    for c in range(1,11):
        common=rng.integers(0,3,size=(3,n)).astype('<f4')
        for condition in ('CTL','LIN'):
            folder=root/(condition+str(c));folder.mkdir()
            G=np.vstack([common,rng.integers(0,3,size=(1,n))]).astype('<f4')
            positions=[100,200,300,400 if condition=='CTL' else 500]
            markers=[dict(marker=f'Chr{c:02d}:{p}:A:C',chromosome=f'Chr{c:02d}',position=p,ref='A',alt='C') for p in positions]
            m.table(folder/'markers.csv',markers);G.tofile(folder/'target.f32')
            panels.append(dict(condition=condition,chromosome=c,markers=m.stamp(folder/'markers.csv'),genotypes=m.stamp(folder/'target.f32')))
    controls=dict(maf=.01,max_missing=.05,n_pcs=3,block_size=7,min_sd_relative=1e-10)
    m.atomic(root/'manifest.json',dict(n=n,panels=panels,frozen_files={},controls=controls,requested_scans=2754))
    for c in range(1,11):m.prepare(SimpleNamespace(root=root,chromosome=c))
    m.design(SimpleNamespace(root=root))
    for c in range(1,11):m.rotate(SimpleNamespace(root=root,chromosome=c))
    m.ready(SimpleNamespace(root=root))
    with np.load(root/'design.npz') as d:PC=d['X'][:,1].copy()
    Y=rng.normal(size=(n,17));Y[:,1]=-Y[:,0];Y[:,2]=7.;Y[:,3]=5+PC
    Y.T.astype('<f8').tofile(root/'inputs/CTL_rrblup.f64')
    m.table(root/'outcomes.csv',[dict(outcome=f'sum_C{i:02d}',kind='sum',numerator=f'C{i:02d}',denominator='',scale='test') for i in range(17)])
    m.table(root/'tasks.csv',[dict(task=1,condition='CTL',model='rrblup',batch=1,first=1,last=17)])
    script=Path(__file__).resolve().parents[1]/'scripts/sorghum_lipid_gwas.R'
    result=subprocess.run(['Rscript','--vanilla',str(script),str(root),'1'],capture_output=True,text=True)
    if result.returncode:raise AssertionError(result.stdout+result.stderr)
    out=root/'batches/1';summary=m.rows(out/'scan_summary.csv')
    assert len(summary)==17 and summary[2]['status']=='skipped_constant' and summary[3]['status']=='skipped_covariate_explained'
    assert (out/'complete.json').exists()
    def assoc(i):
        with gzip.open(out/f'sum_C{i:02d}'/'associations.tsv.gz','rt') as f:
            import csv
            return list(csv.DictReader(f,delimiter='\t'))
    a,b=assoc(0),assoc(1)
    assert len(a)==len(b)>0
    np.testing.assert_allclose([float(x['p_value']) for x in a],[float(x['p_value']) for x in b],rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose([float(x['beta']) for x in a],[-float(x['beta']) for x in b],rtol=1e-10,atol=1e-12)
print('Shared union genotypes, binary rotations, full R batch, constant/PC skips, gzip outputs and reciprocal p-value invariance passed; synthetic data only.')
