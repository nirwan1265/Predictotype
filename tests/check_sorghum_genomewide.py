"""Synthetic QC/checkpoint tests and optional real-bcftools format checks."""
import gzip
from pathlib import Path
import shutil
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import sorghum_genomewide_imputation as m

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);out=root/'window';out.mkdir()
    fasta=root/'reference.nuclear.fa';fasta.write_text('>Chr01\n'+('A'*60+'\n')*4)
    Path(str(fasta)+'.fai').write_text('Chr01\t240\t7\t60\t61\n')
    assert m.fasta_slice(root,'Chr01',58,123)==b'A'*66
    ids=[f'S{i}' for i in range(20)];targets=[f'T{i}' for i in range(10)]
    m.atomic(root/'source_samples.json',ids);m.atomic(root/'target_samples.json',targets)
    source=[];target=[]
    for pos in range(1,222):
        calls=['0/0','1/1']*10;ref,alt='A','C'
        if pos==1:alt='T'
        if pos==3:ref='G'
        if pos==4:calls=['0/0']*20
        if pos==5:calls[:2]=['./.']*2
        if pos==6:calls[0]='./.'  # Exactly 5% missing: retain.
        r=['Chr01',str(pos),ref,alt,*calls];source.append(r)
        if pos==2:source.append(r.copy())
        target.append(['Chr01',str(pos),'A','C',*(['0/0']*10)])
    original_samples,original_region=m.samples,m.region
    m.samples=lambda *args:targets
    m.region=lambda path,*args:iter(source if str(path)=='source' else target)
    manifest=dict(bcftools='unused',source={'path':'source'},target={'path':'target'},
                  controls=dict(maf=.01,max_missing=.05,min_anchor_call_rate=.1,cm_per_mb=1.))
    w=dict(chromosome='Chr01',length=240,start=1,end=240,core_start=1,core_end=201)
    prepared=m.prepare(root,w,manifest,'signature',out)
    assert prepared['reference_variants']==216 and prepared['core_variants']==196
    assert '\nChr01\t6\t' in Path(prepared['reference_vcf']).read_text()
    assert m.prepare(root,w,manifest,'signature',out)==prepared
    with Path(prepared['reference_vcf']).open('a') as f:f.write('tampered\n')
    try:m.prepare(root,w,manifest,'signature',out)
    except ValueError:pass
    else:raise AssertionError('Corrupt prepared inputs accepted')
    m.samples,m.region=original_samples,original_region
    windows=m.tiles(25,10,2)
    assert [(r['core_start'],r['core_end']) for r in windows]==[(1,10),(11,20),(21,25)]
    assert sum(r['core_end']-r['core_start']+1 for r in windows)==25

bcf=shutil.which('bcftools')
if bcf:
    header=('##fileformat=VCFv4.2\n##contig=<ID=Chr01,length=1000>\n'
            '##INFO=<ID=DR2,Number=1,Type=Float,Description="Estimated quality">\n'
            '##INFO=<ID=IMP,Number=0,Type=Flag,Description="Imputed">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT0\tT1\n')
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);m.atomic(root/'target_samples.json',['T0','T1'])
        for name,dr2 in [('normal',.9),('empty_quality',.1)]:
            out=root/name;out.mkdir();vcf=out/'input.vcf.gz'
            with gzip.open(vcf,'wt') as f:
                f.write(header)
                f.write(f'Chr01\t10\ta\tA\tC\t.\tPASS\tDR2={dr2};IMP\tGT:DS\t0|0:0\t1|1:2\n')
                f.write('Chr01\t20\tb\tG\tT\t.\tPASS\tDR2=0.6\tGT:DS\t0|1:1\t0|0:0\n')
                f.write('Chr01\t50\tc\tA\tG\t.\tPASS\tDR2=1\tGT:DS\t0|0:0\t1|1:2\n')
            p=dict(window=dict(chromosome='Chr01',core_start=1,core_end=30),core_variants=2,
                   core_marker_sha256=m.marker_hash([('Chr01',10,'A','C'),('Chr01',20,'G','T')]))
            result=m.core_outputs(root,out,dict(bcftools=bcf,controls=dict(min_dr2=.8)),'signature',p,vcf)
            assert result['files']['full']['variants']==2
            assert result['files']['quality']['variants']==(1 if name=='normal' else 0)
            file=Path(result['files']['full']['path'])
            info=result['files']['full'];m.inventory(file,Path(bcf),['T0','T1'],2,info['marker_sha256'],info['sha256'])
    print('Real-bcftools core trimming, dosage checks, indexing and empty quality output passed.')
else:print('bcftools unavailable: integration checks skipped.')
print('Genome-wide QC boundaries, duplicate removal, reference slicing and checkpoint checks passed. No imputation or models fitted.')
