"""Build a marker-major Ames DS / observed Goodman GT panel from successful cores."""
import sys, json, csv, gzip, shutil
from collections import deque, Counter
from pathlib import Path
import numpy as np
from prepare_maize_regional_prediction import rows, table, GT, aligned_target
from maize_hpc_tasks import rows as plan

def accuracy(data):
    n=sum(int(x['n']) for x in data)
    called=sum(int(x['called']) for x in data)
    r=[float(x['dosage_r2']) for x in data if x['dosage_r2']]
    carriers=[float(x['minor_carrier_concordance']) for x in data if x['minor_carrier_concordance']]
    return dict(masked_sites=len(data), evaluable=n, called=called, defined_r2=len(r),
        mean_site_r2=float(np.mean(r)) if r else None,
        mean_site_carrier_concordance=float(np.mean(carriers)) if carriers else None,
        concordance=sum(round(float(x['concordance'])*int(x['called'])) for x in data if int(x['called']))/called if called else None,
        dosage_rmse=(sum(float(x['dosage_rmse'])**2*int(x['n']) for x in data if int(x['n']))/n)**.5 if n else None)

def check(ok, msg):
    if not ok: raise ValueError(str(msg))

def header(f):
    for line in f:
        if line.startswith('#CHROM'):
            ids=line.rstrip().split('\t')[9:]
            check(len(set(ids))==len(ids), 'duplicate samples')
            return ids
    raise ValueError('missing header')

def region(chrom, root, out, cores):
    dest=out/str(chrom)
    dest.mkdir()
    recent=deque()
    last=0
    samples=None
    masked=[]
    counts=Counter()
    with (dest/'matrix.f32').open('wb') as binary, gzip.open(dest/'qc.csv.gz','wt') as audit:
        writer=csv.writer(audit)
        writer.writerow(['marker','DR2','type','ames_maf','reason'])
        for row in cores:
            path=root/'chunks'/row['directory']
            lo,hi=int(row['core_start']),int(row['core_end'])
            masked.extend(x for x in rows(path/'per_variant_accuracy.csv') if lo<=int(x['position'])<=hi)
            with (path/'reference.unphased.vcf').open() as g,gzip.open(path/'core.imputed.vcf.gz','rt') as f:
                target,source=header(g),header(f)
                check(len(source)==1942 and len(target)==207 and not set(source)&set(target),path)
                if samples is None: samples=[source,target]
                check(samples==[source,target], 'sample order changed '+str(path))
                ref={}
                for line in g:
                    a=line.rstrip().split('\t',9)
                    pos=int(a[1])
                    if lo<=pos<=hi:
                        check(a[0]==chrom and pos not in ref and a[8]=='GT',path)
                        ref[pos]=a
                for line in f:
                    a=line.rstrip().split('\t',9)
                    pos=int(a[1])
                    check(a[0]==chrom and lo<=pos<=hi and pos>last and pos in ref,(path,pos))
                    last=pos
                    b=ref.pop(pos)
                    check(set(a[3:5])==set(b[3:5]),'allele mismatch')
                    marker=':'.join([chrom,a[1],a[3],a[4]])
                    info=dict(x.partition('=')[::2] for x in a[7].split(';'))
                    kind='untyped' if 'IMP' in info else 'anchor'
                    dr=info.get('DR2','.')
                    maf=''
                    reason='low_or_missing_DR2'
                    if dr!='.' and .8<=float(dr)<=1:
                        idx=a[8].split(':').index('DS')
                        vals=[x.split(':')[idx] for x in a[9].split('\t')]
                        ds=np.array([v if v!='.' else 'nan' for v in vals],dtype=float)
                        check(len(ds)==len(source) and np.all(np.isnan(ds)|((ds>=0)&(ds<=2))),marker)
                        reason='missing'
                        if np.isnan(ds).mean()<=.05:
                            mu=np.nanmean(ds)
                            maf=min(mu/2,1-mu/2)
                            z=np.nan_to_num(ds-mu)
                            norm=np.linalg.norm(z)
                            reason='low_maf_or_constant'
                            if maf>=.01 and norm>1e-8:
                                z/=norm
                                while recent and pos-recent[0][0]>50000: recent.popleft()
                                reason='LD'
                                if not any((z@prev)**2>.2 for _,prev in recent):
                                    recent.append((pos,z))
                                    gt=np.array([GT[x] if x in GT else np.nan for x in b[9].split('\t')])
                                    check(len(gt)==len(target),marker)
                                    gt=aligned_target(gt,*a[3:5],*b[3:5])
                                    np.concatenate((ds,gt)).astype('<f4').tofile(binary)
                                    reason='kept'
                    counts[reason]+=1
                    writer.writerow([marker,dr,kind,maf,reason])
                check(not ref,'incomplete core '+str(path))
            print(path.name,dict(counts),flush=True)
    check(counts['kept']>0,chrom)
    (dest/'samples.json').write_text(json.dumps(samples))
    table(dest/'masked.csv',masked,list(masked[0]))
    (dest/'done.json').write_text(json.dumps(dict(counts=counts,accuracy=accuracy(masked))))

def combine(out):
    masked=[]
    samples=None
    summary=[]
    kept=0
    quality={k:[] for k in ("anchor","untyped")}
    with (out/'matrix.f32').open('xb') as binary,(out/'markers.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow(['marker','chromosome','position','ref','alt','DR2','type','ames_maf'])
        for c in range(1,11):
            d=out/str(c)
            stats=json.loads((d/'done.json').read_text())
            ids=json.loads((d/'samples.json').read_text())
            if samples is None:samples=ids
            check(ids==samples,'cross-chromosome sample mismatch')
            masked.extend(rows(d/'masked.csv'))
            count=0
            with gzip.open(d/'qc.csv.gz','rt') as audit:
                for x in csv.DictReader(audit):
                    quality[x['type']].append(float(x['DR2']) if x['DR2']!='.' else np.nan)
                    if x['reason']=='kept':
                        count+=1
                        w.writerow([x['marker'],*x['marker'].split(':'),x['DR2'],x['type'],x['ames_maf']])
            check(count==stats['counts']['kept'] and (d/'matrix.f32').stat().st_size==count*2149*4,c)
            with (d/'matrix.f32').open('rb') as src:shutil.copyfileobj(src,binary)
            kept+=count
            summary.append(dict(chromosome=c,**stats['counts'],**stats['accuracy']))
    table(out/'by_chromosome.csv',summary,sorted(set().union(*(x.keys() for x in summary))))
    table(out/'samples.csv',[dict(sample=s,panel=p) for p,group in zip(['Ames','Goodman'],samples) for s in group],['sample','panel'])
    result=dict(markers=kept,accuracy=accuracy(masked),layout='little-endian float32, marker-major, 1942 Ames then 207 Goodman, NaN missing')
    result['estimated_DR2']={k:dict(total=len(v),defined=int(np.isfinite(v).sum()),median=float(np.nanmedian(v)),mean=float(np.nanmean(v)),ge_08=int((np.asarray(v)>=.8).sum())) for k,v in quality.items()}
    (out/'summary.json').write_text(json.dumps(result,indent=2))
    print(result)

if __name__=='__main__':
    root,out=map(Path,sys.argv[1:3])
    task=sys.argv[3]
    data=rows(root/'hpc_chunk_status.csv')
    check([x['directory'] for x in data]==[x['directory'] for x in plan()],'unexpected manifest')
    good=[x for x in data if x['status']=='ok']
    check(len(good)==417,'unexpected core count')
    if task=='combine':
        combine(out)
    else:
        region(task,root,out,[x for x in good if x['chromosome']==task])
