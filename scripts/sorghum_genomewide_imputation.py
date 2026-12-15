"""Buffered genome-wide SAP-reference imputation of Lasky genotypes on HPC.

Actions freeze/task/merge/report. Freeze snapshots code and inputs; tasks have
validated checkpoints and trim to disjoint cores before chromosome merging.
No lipid phenotypes or phenotype models are used.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from collections import Counter

import numpy as np
from sorghum_imputation_pilot import decode,region,samples,write_vcf

PROJECT=Path('/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1')
ENV=Path('/usr/local/usrapps/maize/ntanduk/maize-impute/bin')


def read(path):return json.loads(path.read_text())


def atomic(path,value):
    tmp=path.with_name(path.name+f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n');os.replace(tmp,path)


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()


def stamp(path):
    s=path.stat();return dict(path=str(path.resolve()),bytes=s.st_size,mtime_ns=s.st_mtime_ns)


def table(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def tiles(length,core,buffer):
    return [dict(core_start=s,core_end=min(length,s+core-1),start=max(1,s-buffer),end=min(length,s+core-1+buffer))
            for s in range(1,length+1,core)]


def marker_hash(records):
    h=hashlib.sha256()
    for c,p,ref,alt in records:h.update(f'{c}\t{p}\t{ref}\t{alt}\n'.encode())
    return h.hexdigest()


def inventory(path,bcf,expected_ids,expected_n=None,expected_hash=None,expected_file_sha=None):
    if not path.is_file():raise FileNotFoundError(path)
    file_sha=sha(path)
    if expected_file_sha is not None and file_sha!=expected_file_sha:raise ValueError('VCF checksum changed: '+str(path))
    actual=samples(path,bcf)
    if actual!=expected_ids:raise ValueError('VCF sample order mismatch: '+str(path))
    subprocess.run([str(bcf),'index','-f',str(path)],check=True,capture_output=True)
    command=[str(bcf),'query','-f','%CHROM\t%POS\t%REF\t%ALT\n',str(path)]
    p=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    h=hashlib.sha256();n=0;previous=None
    for line in p.stdout:
        c,pos,ref,alt=line.rstrip().split('\t');key=(c,int(pos))
        if previous is not None and key<=previous:raise ValueError('Unsorted/duplicate VCF coordinate')
        previous=key;h.update(line.encode());n+=1
    errors=p.stderr.read()
    if p.wait():raise RuntimeError(errors)
    if expected_n is not None and n!=expected_n:raise ValueError('Variant count mismatch: '+str(path))
    if expected_hash is not None and h.hexdigest()!=expected_hash:raise ValueError('Marker identity mismatch: '+str(path))
    return dict(path=str(path.resolve()),variants=n,marker_sha256=h.hexdigest(),sha256=file_sha,bytes=path.stat().st_size)


def freeze(a):
    from sorghum_assembly_audit import download_reference
    from sorghum_liftover_audit import load_fasta
    if a.root.exists():raise FileExistsError('Choose a fresh genome-wide root; existing runs are preserved')
    rebuild=read(a.project/'sorghum-lipids-work/lasky-hapmap-v3-01/report.json')
    if not rebuild.get('complete') or not rebuild['coordinate_evidence_gate']:raise ValueError('Reconstruction not complete')
    validation={}
    for chrom in ('Chr01','Chr05','Chr10'):
        folder=a.project/'sorghum-lipids-work/pilot-validation-01'/chrom
        if not (folder/'complete.json').exists():raise ValueError('Incomplete pilot '+chrom)
        for mode in ('heldout_sap','masked_lasky'):
            r=read(folder/mode/'accuracy_summary.json')
            if not (r['dosage_rmse']<r['reference_mean_dosage_baseline_rmse'] and
                    r['hard_call_concordance']>r['reference_major_genotype_baseline_concordance']):
                raise ValueError('Pilot did not beat its baselines')
            validation[chrom+'/'+mode]=r
    source_ids=samples(a.sap,a.bcftools);all_targets=samples(a.target,a.bcftools)
    expected_ids=(a.project/'sorghum-lipids-work/audit-01/sap_samples.txt').read_text().splitlines()
    if source_ids!=expected_ids or a.target.resolve()!=Path(rebuild['output_bcf']).resolve():
        raise ValueError('Inputs differ from the audited source or reconstructed target')
    target_ids=[s for s in all_targets if s.split('.')[0] not in set(source_ids)]
    if not target_ids:raise ValueError('No non-overlapping target IDs')
    fasta,provenance=download_reference('GCF_000003195.3_Sorghum_bicolor_NCBIv3',a.project/'references',True)
    genome=load_fasta(fasta)
    header=subprocess.run([str(a.bcftools),'view','-h',str(a.sap)],capture_output=True,text=True,check=True).stdout
    if '##reference=GCF_000003195.3' not in header:raise ValueError('Source reference declaration changed')
    for c in range(1,11):
        if f'##contig=<ID=Chr{c:02d},length={len(genome[str(c)])}>' not in header:
            raise ValueError('Source chromosome length mismatch')
    a.root.mkdir(parents=True);(a.root/'code').mkdir();(a.root/'windows').mkdir();(a.root/'chromosomes').mkdir()
    originals=['sorghum_genomewide_imputation.py','sorghum_imputation_pilot.py','arabidopsis_imputation_pilot.py',
               'sorghum_assembly_audit.py','sorghum_liftover_audit.py']
    for name in originals:shutil.copy2(Path(__file__).parent/name,a.root/'code'/name)
    fai=[];canonical=a.root/'reference.nuclear.fa'
    with canonical.open('wb') as f:
        for c in range(1,11):
            name=f'Chr{c:02d}';seq=genome[str(c)].encode();f.write(('>'+name+'\n').encode());offset=f.tell()
            for start in range(0,len(seq),60):f.write(seq[start:start+60]+b'\n')
            fai.append((name,len(seq),offset,60,61))
    Path(str(canonical)+'.fai').write_text(''.join('\t'.join(map(str,r))+'\n' for r in fai))
    windows=[]
    for name,length,*_ in fai:
        for row in tiles(length,a.core_mb*1000000,a.buffer_mb*1000000):
            windows.append(dict(task=len(windows)+1,chromosome=name,length=length,**row))
    table(a.root/'windows.csv',windows)
    table(a.root/'excluded_prefix_aliases.csv',[dict(sample=s,source_prefix=s.split('.')[0]) for s in all_targets if s not in target_ids])
    atomic(a.root/'source_samples.json',source_ids);atomic(a.root/'target_samples.json',target_ids)
    manifest=dict(genome_build='Sorghum_bicolor_NCBIv3',source=stamp(a.sap),source_index=stamp(Path(str(a.sap)+'.tbi')),
        target=stamp(a.target),target_index=stamp(Path(str(a.target)+'.csi')),reference=provenance,
        canonical_fasta_sha256=sha(canonical),canonical_fasta=stamp(canonical),canonical_fai=stamp(Path(str(canonical)+'.fai')),
        source_samples=len(source_ids),input_targets=len(all_targets),
        retained_targets=len(target_ids),excluded_prefix_aliases=len(all_targets)-len(target_ids),windows=windows,
        controls=dict(maf=.01,max_missing=.05,min_anchor_call_rate=.1,min_dr2=.8,ne=100000,seed=123,
                      cm_per_mb=1.,threads=4,memory_gb=16,core_mb=a.core_mb,buffer_mb=a.buffer_mb),
        bcftools=str(a.bcftools.resolve()),java=str((ENV/'java').resolve()),
        jar=str((a.project.parent/'software/beagle.27Feb25.75f.jar').resolve()),pilot_validation=validation,
        code_sha256={p.name:sha(p) for p in sorted((a.root/'code').glob('*.py'))},
        interpretation='Reference-based genotype imputation; no lipid phenotype prediction or independent target-truth validation')
    atomic(a.root/'manifest.json',manifest)
    print(json.dumps(dict(root=str(a.root),windows=len(windows),source_samples=len(source_ids),targets=len(target_ids)),indent=2))


def check_inputs(root):
    manifest=read(root/'manifest.json')
    for field in ('source','source_index','target','target_index','canonical_fasta','canonical_fai'):
        if stamp(Path(manifest[field]['path']))!=manifest[field]:raise ValueError('Input changed: '+field)
    for name,digest in manifest['code_sha256'].items():
        if sha(root/'code'/name)!=digest:raise ValueError('Frozen code changed: '+name)
    signature=sha(root/'manifest.json')
    return manifest,signature


def fasta_slice(root,chrom,start,end):
    records=[line.split('\t') for line in Path(str(root/'reference.nuclear.fa')+'.fai').read_text().splitlines()]
    r=next(r for r in records if r[0]==chrom);length,offset,width,stride=map(int,r[1:])
    if not 1<=start<=end<=length:raise ValueError('Invalid reference interval')
    begin=offset+(start-1)//width*stride+(start-1)%width
    finish=offset+(end-1)//width*stride+(end-1)%width
    with (root/'reference.nuclear.fa').open('rb') as f:f.seek(begin);seq=f.read(finish-begin+1).replace(b'\n',b'')
    if len(seq)!=end-start+1:raise ValueError('FAI slice length mismatch')
    return seq


def prepare(root,w,m,signature,out):
    checkpoint=out/'prepared.json'
    if checkpoint.exists():
        saved=read(checkpoint)
        if saved['signature']!=signature:raise ValueError('Preparation signature mismatch')
        for key in ('reference_vcf','target_vcf','map'):
            if not Path(saved[key]).is_file():raise FileNotFoundError(saved[key])
            if sha(Path(saved[key]))!=saved['input_sha256'][key]:raise ValueError('Prepared input checksum changed')
        return saved
    attempt=Path(tempfile.mkdtemp(prefix='prepare-',dir=out));bcf=Path(m['bcftools']);qc=Counter()
    ids=read(root/'source_samples.json');target_ids=read(root/'target_samples.json');all_ids=samples(Path(m['target']['path']),bcf)
    ix=[all_ids.index(s) for s in target_ids];seq=fasta_slice(root,w['chromosome'],w['start'],w['end'])
    source={};seen=set();duplicates=set();controls=m['controls']
    for r in region(Path(m['source']['path']),w['chromosome'],w['start'],w['end'],bcf,attempt/'source_query.log'):
        pos=int(r[1]);ref,alt=r[2:4];qc['source_records']+=1
        if pos in seen:duplicates.add(pos)
        seen.add(pos)
        if len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt or {ref,alt} in ({'A','T'},{'C','G'}):
            qc['unsupported_or_ambiguous']+=1;continue
        if seq[pos-w['start']]!=ord(ref):qc['reference_mismatch']+=1;continue
        if len(r[4:])!=len(ids):raise ValueError('Source genotype count mismatch')
        g=decode(r[4:]);observed=g[g>=0]
        if len(g)-len(observed)>controls['max_missing']*len(g)+1e-9:qc['missingness']+=1;continue
        af=float(observed.mean()/2)
        if min(af,1-af)<controls['maf']:qc['low_maf']+=1;continue
        if np.ptp(observed)==0:qc['constant']+=1;continue
        source[pos]=(ref,alt,g)
    for p in duplicates:source.pop(p,None)
    qc['duplicate_positions']=len(duplicates)
    positions=np.array(sorted(source),dtype=np.int64)
    core=[int(p) for p in positions if w['core_start']<=p<=w['core_end']]
    if not core:raise ValueError('No QC-passing core markers; inspect this window rather than silently dropping it')
    if len(positions)<100:raise ValueError('Too few QC-passing reference markers')
    anchors={};seen=set();duplicates=set()
    for r in region(Path(m['target']['path']),w['chromosome'],w['start'],w['end'],bcf,attempt/'target_query.log'):
        pos=int(r[1]);qc['target_records']+=1
        if pos in seen:duplicates.add(pos)
        seen.add(pos)
        if pos not in source or tuple(r[2:4])!=source[pos][:2]:qc['target_not_in_reference_or_allele_mismatch']+=1;continue
        if len(r[4:])!=len(all_ids):raise ValueError('Target genotype count mismatch')
        g=decode(r[4:])[ix]
        if (g>=0).mean()<controls['min_anchor_call_rate']:qc['low_anchor_call_rate']+=1;continue
        anchors[pos]=g
    for p in duplicates:anchors.pop(p,None)
    if len(anchors)<20:raise ValueError('Too few compatible anchors; review buffer and reference coverage')
    alleles={p:v[:2] for p,v in source.items()};ap=sorted(anchors)
    write_vcf(attempt/'reference.vcf',ids,w['chromosome'],w['length'],positions,alleles,[source[int(p)][2] for p in positions])
    write_vcf(attempt/'target.vcf',target_ids,w['chromosome'],w['length'],ap,alleles,[anchors[p] for p in ap])
    map_path=attempt/'region.map'
    map_path.write_text(f"{w['chromosome']}\tstart\t0\t{w['start']}\n{w['chromosome']}\tend\t{(w['end']-w['start'])/1e6*controls['cm_per_mb']}\t{w['end']}\n")
    record=dict(signature=signature,window=w,reference_variants=len(positions),core_variants=len(core),anchors=len(anchors),qc=dict(qc),
                reference_vcf=str((attempt/'reference.vcf').resolve()),target_vcf=str((attempt/'target.vcf').resolve()),map=str(map_path.resolve()),
                marker_sha256=marker_hash((w['chromosome'],int(p),*source[int(p)][:2]) for p in positions),
                core_marker_sha256=marker_hash((w['chromosome'],p,*source[p][:2]) for p in core))
    record['input_sha256']={k:sha(Path(record[k])) for k in ('reference_vcf','target_vcf','map')}
    atomic(checkpoint,record);return record


def beagle(root,out,m,signature,p,stage,arguments,ids):
    checkpoint=out/(stage+'_complete.json');bcf=Path(m['bcftools'])
    if checkpoint.exists():
        saved=read(checkpoint)
        if saved['signature']!=signature:raise ValueError('Phase signature mismatch')
        inventory(Path(saved['path']),bcf,ids,p['reference_variants'],p['marker_sha256'],saved['sha256'])
        return Path(saved['path'])
    attempt=Path(tempfile.mkdtemp(prefix=stage+'-',dir=out));prefix=attempt/'output';c=m['controls']
    command=[m['java'],f"-Xmx{c['memory_gb']}g",'-jar',m['jar'],*arguments,'out='+str(prefix.resolve()),
             'map='+p['map'],'ne='+str(c['ne']),'seed='+str(c['seed']),'nthreads='+str(c['threads'])]
    atomic(attempt/'command.json',command)
    print('Running '+stage+' '+str(out),flush=True)
    with (attempt/'console.log').open('w') as f:subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,check=True)
    output=Path(str(prefix)+'.vcf.gz')
    checked=inventory(output,bcf,ids,p['reference_variants'],p['marker_sha256'])
    atomic(checkpoint,dict(signature=signature,**checked));return output


def parse_quality(info):
    values=dict(x.split('=',1) for x in info.split(';') if '=' in x)
    try:value=float(values['DR2'])
    except (KeyError,ValueError):return None
    return value if math.isfinite(value) and 0<=value<=1 else None


def core_outputs(root,out,m,signature,p,imputed):
    w=p['window'];ids=read(root/'target_samples.json');bcf=Path(m['bcftools']);streams={};logs={};processes={}
    attempt=Path(tempfile.mkdtemp(prefix='core-',dir=out));counts=Counter();hist=Counter();digest=hashlib.sha256()
    try:
        for name in ('full','quality'):
            logs[name]=(attempt/(name+'.log')).open('w')
            processes[name]=subprocess.Popen([str(bcf),'view','-Oz','-o',str(attempt/(name+'.vcf.gz'))],stdin=subprocess.PIPE,stderr=logs[name],text=True)
            streams[name]=processes[name].stdin
        with gzip.open(imputed,'rt') as f:
            for line in f:
                if line.startswith('#'):
                    if line.startswith('#CHROM') and line.rstrip().split('\t')[9:]!=ids:raise ValueError('Imputed sample order mismatch')
                    for stream in streams.values():stream.write(line)
                    continue
                r=line.rstrip('\r\n').split('\t');pos=int(r[1])
                if not w['core_start']<=pos<=w['core_end']:continue
                if r[0]!=w['chromosome'] or len(r)!=9+len(ids):raise ValueError('Imputed chromosome/column mismatch')
                fmt=r[8].split(':')
                if 'DS' not in fmt:raise ValueError('Missing dosage field')
                di=fmt.index('DS');ds=np.fromiter((float(cell.split(':')[di]) for cell in r[9:]),dtype=np.float32,count=len(ids))
                if not np.isfinite(ds).all() or np.any((ds<0)|(ds>2)):raise ValueError('Invalid genotype dosage')
                digest.update(f'{r[0]}\t{pos}\t{r[3]}\t{r[4]}\n'.encode());counts['full_variants']+=1
                kind='untyped' if 'IMP' in r[7].split(';') else 'typed';counts[kind]+=1
                dr2=parse_quality(r[7]);streams['full'].write(line)
                if dr2 is None:counts['missing_dr2']+=1
                else:
                    hist[min(19,int(dr2*20))]+=1
                    if dr2>=m['controls']['min_dr2']:
                        streams['quality'].write(line);counts['quality_variants']+=1;counts[kind+'_quality']+=1
        for stream in streams.values():stream.close()
        for proc in processes.values():
            if proc.wait():raise RuntimeError('Core compression failed')
    except BaseException:
        for proc in processes.values():
            if proc.poll() is None:proc.kill()
            proc.wait()
        raise
    finally:
        for log in logs.values():log.close()
    if counts['full_variants']!=p['core_variants'] or digest.hexdigest()!=p['core_marker_sha256']:
        raise ValueError('Core marker count/identity mismatch')
    checked={}
    for name in ('full','quality'):
        n=counts['full_variants' if name=='full' else 'quality_variants']
        checked[name]=inventory(attempt/(name+'.vcf.gz'),bcf,ids,n,p['core_marker_sha256'] if name=='full' else None)
    done=dict(signature=signature,window=w,counts=dict(counts),dr2_histogram_005_bins=dict(hist),files=checked)
    atomic(out/'complete.json',done);return done


def task(a):
    m,signature=check_inputs(a.root)
    if not 1<=a.task<=len(m['windows']):raise ValueError('Unknown task')
    w=m['windows'][a.task-1];out=a.root/'windows'/f"{w['chromosome']}_{w['core_start']:09d}_{w['core_end']:09d}"
    out.mkdir(exist_ok=True)
    if (out/'complete.json').exists():
        done=read(out/'complete.json')
        if done['signature']!=signature:raise ValueError('Completion signature mismatch')
        for info in done['files'].values():inventory(Path(info['path']),Path(m['bcftools']),read(a.root/'target_samples.json'),info['variants'],info['marker_sha256'],info['sha256'])
        print('Verified completed task '+str(a.task));return
    p=prepare(a.root,w,m,signature,out)
    if a.prepare_only:print(json.dumps(p,indent=2));return
    reference=beagle(a.root,out,m,signature,p,'phase',['gt='+p['reference_vcf']],read(a.root/'source_samples.json'))
    imputed=beagle(a.root,out,m,signature,p,'impute',['gt='+p['target_vcf'],'ref='+str(reference),'impute=true','gp=false'],read(a.root/'target_samples.json'))
    print(json.dumps(core_outputs(a.root,out,m,signature,p,imputed),indent=2))


def merge(a):
    m,signature=check_inputs(a.root);ids=read(a.root/'target_samples.json');chrom=f'Chr{a.chromosome:02d}'
    windows=[w for w in m['windows'] if w['chromosome']==chrom];records=[]
    if not windows:raise ValueError('Unknown chromosome')
    out=a.root/'chromosomes'/chrom;out.mkdir(exist_ok=True)
    if (out/'complete.json').exists():
        done=read(out/'complete.json')
        if done['signature']!=signature:raise ValueError('Merge signature mismatch')
        for info in done['files'].values():inventory(Path(info['path']),Path(m['bcftools']),ids,info['variants'],info['marker_sha256'],info['sha256'])
        return
    for w in windows:
        folder=a.root/'windows'/f"{chrom}_{w['core_start']:09d}_{w['core_end']:09d}"
        record=read(folder/'complete.json')
        if record['signature']!=signature:raise ValueError('Window signature mismatch')
        records.append(record)
    checked={}
    for kind in ('full','quality'):
        expected=sum(r['files'][kind]['variants'] for r in records);attempt=Path(tempfile.mkdtemp(prefix=kind+'-',dir=out))
        paths=[r['files'][kind]['path'] for r in records]
        for r in records:
            info=r['files'][kind];inventory(Path(info['path']),Path(m['bcftools']),ids,info['variants'],info['marker_sha256'],info['sha256'])
        with (attempt/'concat.log').open('w') as log:
            subprocess.run([m['bcftools'],'concat','-Oz','--threads','3','-o',str(attempt/'merged.vcf.gz'),*paths],stderr=log,check=True)
        checked[kind]=inventory(attempt/'merged.vcf.gz',Path(m['bcftools']),ids,expected)
    atomic(out/'complete.json',dict(signature=signature,chromosome=chrom,windows=len(records),files=checked))


def report(a):
    m,signature=check_inputs(a.root);rows=[]
    for c in range(1,11):
        r=read(a.root/'chromosomes'/f'Chr{c:02d}'/'complete.json')
        if r['signature']!=signature:raise ValueError('Chromosome signature mismatch')
        rows.append(dict(chromosome=r['chromosome'],windows=r['windows'],targets=m['retained_targets'],
                         full_variants=r['files']['full']['variants'],quality_variants=r['files']['quality']['variants'],
                         full_vcf=r['files']['full']['path'],quality_vcf=r['files']['quality']['path']))
    table(a.root/'chromosome_summary.csv',rows)
    atomic(a.root/'complete.json',dict(chromosomes=10,windows=len(m['windows']),targets=m['retained_targets'],
        full_variants=sum(r['full_variants'] for r in rows),quality_variants=sum(r['quality_variants'] for r in rows),
        min_dr2=m['controls']['min_dr2'],phenotype_models_fitted=False,
        limitations=['DR2 is estimated, not measured untyped-target accuracy.','Known prefix aliases excluded; unidentified aliases and relatives remain possible.',
                     'Source input had pre-existing full-cohort MAF filtering; original target HapMaps were previously imputed.',
                     'QC-filtered markers are not yet source-LD pruned.']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('freeze','task','merge','report'))
    p.add_argument('--project',type=Path,default=PROJECT);p.add_argument('--root',type=Path,default=PROJECT/'genomewide-v1')
    p.add_argument('--sap',type=Path,default=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data/SAP/SAP_bialleles_MAF_0.05.vcf.gz'))
    p.add_argument('--target',type=Path,default=PROJECT/'sorghum-lipids-work/lasky-hapmap-v3-01/lasky.ncbi_v3.bcf')
    p.add_argument('--bcftools',type=Path,default=ENV/'bcftools')
    p.add_argument('--core-mb',type=int,default=10);p.add_argument('--buffer-mb',type=int,default=2)
    p.add_argument('--task',type=int);p.add_argument('--chromosome',type=int);p.add_argument('--prepare-only',action='store_true')
    a=p.parse_args();a.root=a.root.resolve()
    if a.core_mb<1 or a.buffer_mb<1:p.error('Positive core and buffer sizes required')
    if a.action=='task' and a.task is None:p.error('--task required')
    if a.action=='merge' and (a.chromosome is None or not 1<=a.chromosome<=10):p.error('--chromosome 1..10 required')
    globals()[a.action](a)
