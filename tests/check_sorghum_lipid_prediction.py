"""Exercise source-only QC, actual PLINK pruning and aligned dosage exports.

Uses tiny synthetic VCFs, never real phenotypes and never fits prediction models.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import sorghum_lipid_prediction as m

p=argparse.ArgumentParser();p.add_argument('--plink',required=True);p.add_argument('--bcftools',default=shutil.which('bcftools'));a=p.parse_args()
assert m.source_qc(np.array([0.,2.]*30))
assert not m.source_qc(np.zeros(60))
g=np.array([0.,2.]*30);g[:3]=np.nan;assert m.source_qc(g)
g[3]=np.nan;assert not m.source_qc(g)
assert np.isnan(m.decode(['./.','0/.'])).all()
try:m.decode(['2/2'])
except ValueError:pass
else:raise AssertionError('Unsupported genotype accepted')

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);ids=[f'S{i}' for i in range(60)];extra=[f'E{i}' for i in range(10)];targets=['T1','T2']
    rng=np.random.default_rng(123);base=rng.choice([0,2],60)
    data={100:base,110:base.copy(),200:np.zeros(60),300:g.copy(),400:np.zeros(60),600:rng.choice([0,2],60),700:rng.choice([0,2],60).astype(float)}
    data[700][:3]=np.nan
    header=('##fileformat=VCFv4.2\n##contig=<ID=Chr01,length=10000>\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=DS,Number=1,Type=Float,Description="DS">\n')
    for name,samples in [('sap',ids+extra),('target',targets)]:
        path=root/f'{name}.vcf'
        with path.open('w') as f:
            f.write(header+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(samples)+'\n')
            for pos,genotypes in data.items():
                if name=='sap':
                    calls=['./.' if np.isnan(v) else ('0/0' if v==0 else '1/1') for v in genotypes]+['1/1']*10
                    fmt='GT'
                else:calls=['0|0:0.125','1|1:1.875'];fmt='GT:DS'
                f.write(f'Chr01\t{pos}\t.\tA\tC\t.\tPASS\t.\t{fmt}\t'+'\t'.join(calls)+'\n')
        subprocess.run([a.bcftools,'view','-Oz','-o',str(root/f'{name}.vcf.gz'),str(path)],check=True,capture_output=True)
        subprocess.run([a.bcftools,'index','-t',str(root/f'{name}.vcf.gz')],check=True,capture_output=True)
    m.table(root/'panel_tasks.csv',[dict(task=1,condition='CTL',chromosome='Chr01')])
    m.atomic(root/'CTL_samples.json',ids);m.atomic(root/'target_samples.json',targets)
    m.atomic(root/'manifest.json',dict(source=str(root/'sap.vcf.gz'),bcftools=a.bcftools,plink=a.plink,
        code_sha256={},input_sha256={},controls=dict(maf=.01,max_missing=.05,window_kb=50,step=5,r2=.8),
        chromosomes=[dict(chromosome='Chr01',path=str(root/'target.vcf.gz'),sha256=m.sha(root/'target.vcf.gz'),variants=len(data))]))
    m.panel(SimpleNamespace(root=root,task=1))
    out=root/'panels/CTL/Chr01';markers=m.rows(out/'markers.csv');positions={int(r['position']) for r in markers}
    assert positions.isdisjoint({200,300,400})
    assert len(positions & {100,110})==1,'Perfectly linked source markers not pruned'
    s=np.fromfile(out/'source.f32',dtype='<f4').reshape(-1,60)
    t=np.fromfile(out/'target.f32',dtype='<f4').reshape(-1,2)
    for i,row in enumerate(markers):np.testing.assert_equal(s[i],data[int(row['position'])])
    np.testing.assert_allclose(t,np.tile([.125,1.875],(len(markers),1)))
    m.panel(SimpleNamespace(root=root,task=1))
    with (out/'target.f32').open('ab') as f:f.write(b'corrupt')
    try:m.panel(SimpleNamespace(root=root,task=1))
    except ValueError:pass
    else:raise AssertionError('Corrupt export accepted')
print('Source-only QC, actual PLINK LD pruning, dosage orientation/order and checkpoint integrity passed; no models fitted.')
