"""Freeze and prepare source-QC/source-LD panels for SAP lipid prediction.

No GWAS selection; target estimated DR2 defines platform availability only.
Float32 exports are marker-major, little endian, with explicit allele identity.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np

PROJECT=Path('/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1')
ENV=Path('/usr/local/usrapps/maize/ntanduk/maize-impute/bin')
MODELS=('rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn')


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()


def read(p):return json.loads(Path(p).read_text())


def atomic(p,obj):
    p=Path(p);tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj,indent=2)+'\n');os.replace(tmp,p)


def rows(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))


def table(p,data,fields=None):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)


def query(cmd,log):
    with Path(log).open('w') as err:
        p=subprocess.Popen(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=err,text=True)
        try:
            for line in p.stdout:yield line.rstrip('\n').split('\t')
            if p.wait():raise RuntimeError('Command failed; inspect '+str(log))
        finally:
            p.stdout.close()
            if p.poll() is None:p.terminate();p.wait()


def decode(tokens):
    lookup={'0/0':0,'0|0':0,'0/1':1,'1/0':1,'0|1':1,'1|0':1,'1/1':2,'1|1':2,
            './.':np.nan,'.|.':np.nan,'.':np.nan,'0/.':np.nan,'./0':np.nan,'1/.':np.nan,'./1':np.nan,
            '0|.':np.nan,'.|0':np.nan,'1|.':np.nan,'.|1':np.nan}
    try:return np.asarray([lookup[t] for t in tokens],dtype='<f4')
    except KeyError as e:raise ValueError('Unsupported diploid genotype '+str(e)) from e


def source_qc(g,maf=.01,max_missing=.05):
    valid=np.isfinite(g)
    if valid.sum()<2:return False
    freq=float(g[valid].mean())/2
    return bool(1-valid.mean()<=max_missing+1e-12 and min(freq,1-freq)>=maf and np.var(g[valid])>0)


def freeze(a):
    if a.root.exists():raise FileExistsError('Use a fresh prediction root')
    genome=a.project/'genomewide-v1';done=read(genome/'complete.json');m=read(genome/'manifest.json')
    if done['chromosomes']!=10 or done['targets']!=1435 or done['min_dr2']!=.8:raise ValueError('Unexpected imputation completion')
    bcf=Path(m['bcftools']);source=Path(m['source']['path']);stat=source.stat()
    if stat.st_size!=m['source']['bytes'] or stat.st_mtime_ns!=m['source']['mtime_ns']:raise ValueError('SAP input changed')
    plink=a.plink.resolve()
    version=subprocess.run([str(plink),'--version'],capture_output=True,text=True,check=True).stdout.strip()
    if 'PLINK v1.9' not in version:raise ValueError('Require PLINK 1.9')
    a.root.mkdir(parents=True);(a.root/'code').mkdir();(a.root/'panels').mkdir();(a.root/'results').mkdir()
    repo=Path(__file__).resolve().parents[1]
    for rel in ('scripts/sorghum_lipid_prediction.py','scripts/sorghum_lipid_models.R','scripts/slurm/sorghum_lipid_prediction.sbatch','R/preprocessing.R','R/models.R'):
        dest=a.root/'code'/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/rel,dest)
    # On HPC these scripts live at project/scripts; R is staged alongside them.
    source_ids=read(genome/'source_samples.json');targets=read(genome/'target_samples.json')
    if set(source_ids)&set(targets):raise ValueError('Source/target IDs overlap')
    manifests=[];tasks=[];phenotypes={}
    for condition in ('CTL','LIN'):
        src=a.project/'sorghum-lipids-inputs'/f'{condition}_matched_class_sums.csv'
        records=rows(src);traits=[c for c in records[0] if c!='sample']
        if len(traits)!=17 or len({r['sample'] for r in records})!=len(records):raise ValueError('Unexpected phenotype table')
        if not all(np.isfinite(float(r[t])) for r in records for t in traits):raise ValueError('Nonfinite lipid outcome')
        retained=[r for r in records if r['sample'] in set(source_ids)]
        ids=[s for s in source_ids if s in {r['sample'] for r in retained}]
        byid={r['sample']:r for r in retained};retained=[byid[s] for s in ids]
        table(a.root/f'{condition}_phenotypes.csv',retained);atomic(a.root/f'{condition}_samples.json',ids)
        phenotypes[condition]=dict(n_train=len(ids),original_rows=len(records),source_file=str(src),source_sha256=sha(src))
        for c in range(1,11):manifests.append(dict(task=len(manifests)+1,condition=condition,chromosome=f'Chr{c:02d}'))
        for trait in traits:
            for model in MODELS:tasks.append(dict(task=len(tasks)+1,condition=condition,trait=trait,model=model))
    chroms=[]
    for c in range(1,11):
        d=read(genome/'chromosomes'/f'Chr{c:02d}'/'complete.json')['files']['quality']
        chroms.append(dict(chromosome=f'Chr{c:02d}',**d))
    table(a.root/'panel_tasks.csv',manifests);table(a.root/'model_tasks.csv',tasks);atomic(a.root/'target_samples.json',targets)
    code={str(p.relative_to(a.root)):sha(p) for p in (a.root/'code').rglob('*') if p.is_file()}
    inputs={p.name:sha(p) for p in a.root.glob('*.csv')}
    inputs.update({p.name:sha(p) for p in a.root.glob('*samples.json')})
    atomic(a.root/'manifest.json',dict(source=str(source),source_stamp=m['source'],bcftools=str(bcf),plink=str(plink),plink_sha256=sha(plink),plink_version=version,
        chromosomes=chroms,phenotypes=phenotypes,code_sha256=code,input_sha256=inputs,genomewide_completion_sha256=sha(genome/'complete.json'),
        controls=dict(maf=.01,max_missing=.05,window_kb=50,step=5,r2=.8,seed=123),
        target_labels_available=False,environment_covariates=False,
        interpretation='Separate CTL-like and LIN-like log10 matched lipid class scores; no measured landrace accuracy; imputation uses all SAP reference genotypes'))
    print(json.dumps(dict(root=str(a.root),panels=20,prediction_fits=len(tasks),source=phenotypes),indent=2))


def checked(root):
    m=read(root/'manifest.json')
    for rel,d in {**m['code_sha256'],**m['input_sha256']}.items():
        if sha(root/rel)!=d:raise ValueError('Frozen file changed: '+rel)
    return m,sha(root/'manifest.json')


def panel(a):
    m,sig=checked(a.root);spec=rows(a.root/'panel_tasks.csv')[a.task-1]
    condition=spec['condition'];chrom=spec['chromosome'];out=a.root/'panels'/condition/chrom
    if (out/'complete.json').exists():
        d=read(out/'complete.json')
        if d['signature']!=sig:raise ValueError('Stale panel checkpoint')
        for n,digest in d['output_sha256'].items():
            if sha(out/n)!=digest:raise ValueError('Changed panel output '+n)
        return
    if out.exists():raise FileExistsError('Incomplete panel exists; preserve it and inspect before retrying '+str(out))
    out.mkdir(parents=True);ids=read(a.root/f'{condition}_samples.json');targets=read(a.root/'target_samples.json')
    bcf=m['bcftools'];q=next(r for r in m['chromosomes'] if r['chromosome']==chrom);target=Path(q['path'])
    if sha(target)!=q['sha256']:raise ValueError('Imputation file changed')
    if subprocess.run([bcf,'query','-l',str(target)],capture_output=True,text=True,check=True).stdout.splitlines()!=targets:raise ValueError('Target sample order changed')
    keys=set();positions=[]
    for c,p,ref,alt in query([bcf,'query','-f','%CHROM\t%POS\t%REF\t%ALT\n',target],out/'target_sites.log'):
        key=(c,int(p),ref,alt)
        if key in keys or c!=chrom:raise ValueError('Duplicate or wrong chromosome')
        keys.add(key);positions.append((c,p))
    if len(keys)!=q['variants']:raise ValueError('Target variant count changed')
    regions=out/'quality_positions.tsv';regions.write_text(''.join(f'{c}\t{p}\n' for c,p in positions));del positions
    passed=out/'source.qc.vcf';count=0;seen=set();ctrl=m['controls']
    with passed.open('w') as f:
        f.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Diploid GT">\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')
        for row in query([bcf,'query','-R',regions,'-s',','.join(ids),'-f','%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n',m['source']],out/'source_query.log'):
            c,p,ref,alt=row[:4];key=(c,int(p),ref,alt)
            if key not in keys:continue
            if key in seen:raise ValueError('Duplicate source allele key')
            seen.add(key);g=decode(row[4:])
            if len(g)!=len(ids):raise ValueError('Source sample count mismatch')
            if not source_qc(g,ctrl['maf'],ctrl['max_missing']):continue
            marker=f'{c}:{p}:{ref}:{alt}';num=str(int(c.removeprefix('Chr')))
            f.write('\t'.join([num,p,marker,ref,alt,'.','PASS','.','GT',*row[4:]])+'\n');count+=1
    if count<2:raise ValueError('Too few source-QC markers')
    del keys,seen
    command=[m['plink'],'--vcf',str(passed),'--double-id','--keep-allele-order','--chr-set','10','no-xy','--threads','4','--memory','12000',
             '--indep-pairwise',f"{ctrl['window_kb']}kb",str(ctrl['step']),str(ctrl['r2']),'--out',str(out/'ld')]
    with (out/'plink_console.log').open('w') as f:subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,check=True)
    selected=set((out/'ld.prune.in').read_text().splitlines());markers=[]
    with passed.open() as f,(out/'source.f32').open('wb') as dest:
        for line in f:
            if line.startswith('#'):continue
            row=line.rstrip().split('\t')
            if row[2] not in selected:continue
            g=decode(row[9:]);dest.write(g.astype('<f4').tobytes())
            markers.append(dict(marker=row[2],chromosome=chrom,position=int(row[1]),ref=row[3],alt=row[4]))
    if len(markers)!=len(selected) or not markers:raise ValueError('LD marker mismatch')
    table(out/'markers.csv',markers);table(out/'selected_positions.tsv',[dict(chromosome=chrom,position=r['position']) for r in markers])
    reg=out/'selected.regions';reg.write_text(''.join(f"{chrom}\t{r['position']}\n" for r in markers))
    n=0
    with (out/'target.f32').open('wb') as dest:
        for row in query([bcf,'query','-R',reg,'-f','%CHROM\t%POS\t%REF\t%ALT[\t%DS]\n',target],out/'target_dosages.log'):
            c,p,ref,alt=row[:4];marker=f'{c}:{p}:{ref}:{alt}'
            if n>=len(markers) or marker!=markers[n]['marker']:raise ValueError('Source/target allele or marker order differs')
            g=np.asarray([float(v) if v!='.' else np.nan for v in row[4:]],dtype='<f4')
            if len(g)!=len(targets) or np.any(~np.isfinite(g)) or np.any((g<0)|(g>2)):raise ValueError('Invalid target dosage')
            dest.write(g.tobytes());n+=1
    if n!=len(markers):raise ValueError('Missing target SNPs')
    for name,size in [('source.f32',len(ids)),('target.f32',len(targets))]:
        if (out/name).stat().st_size!=4*size*n:raise ValueError('Truncated matrix '+name)
    outputs={name:sha(out/name) for name in ('source.f32','target.f32','markers.csv','ld.prune.in','ld.prune.out')}
    atomic(out/'complete.json',dict(signature=sig,condition=condition,chromosome=chrom,quality_candidates=q['variants'],source_qc=count,
        ld_retained=n,n_train=len(ids),n_target=len(targets),counted_allele='VCF ALT',layout='little-endian float32 marker-major',output_sha256=outputs))
    # Large disposable source text is removed only after verified matrix exports.
    passed.unlink();regions.unlink()
    print(condition,chrom,'source QC',count,'LD retained',n,flush=True)


def ready(a):
    m,sig=checked(a.root);records=[]
    for task in rows(a.root/'panel_tasks.csv'):
        out=a.root/'panels'/task['condition']/task['chromosome'];d=read(out/'complete.json')
        if d['signature']!=sig:raise ValueError('Stale panel')
        for n,digest in d['output_sha256'].items():
            if sha(out/n)!=digest:raise ValueError('Changed panel '+str(out/n))
        records.append({k:d[k] for k in ('condition','chromosome','n_train','n_target','quality_candidates','source_qc','ld_retained')})
    table(a.root/'panel_summary.csv',records)
    atomic(a.root/'panels_ready.json',dict(signature=sig,conditions={t:sum(r['ld_retained'] for r in records if r['condition']==t) for t in ('CTL','LIN')}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['freeze','panel','ready'])
    p.add_argument('--project',type=Path,default=PROJECT);p.add_argument('--root',type=Path,required=True)
    p.add_argument('--plink',type=Path,default=PROJECT/'software/plink-1.9.2/plink');p.add_argument('--task',type=int)
    a=p.parse_args()
    if a.action=='panel' and (a.task is None or not 1<=a.task<=20):p.error('Panel task must be 1..20')
    {'freeze':freeze,'panel':panel,'ready':ready}[a.action](a)
