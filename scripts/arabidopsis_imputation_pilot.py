"""Small masked-panel Beagle pilot; never trains phenotype models.
Default: chr1:1-3000000, score central 1 Mb, hold out 100 accessions.
Python + numpy + Java + Beagle 5.5. Run --help for paths and options.
"""
import argparse
import csv
import gzip
import hashlib
import json
import random
import shutil
import subprocess
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np

BASE = Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data'


def read_csv(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def table(path, rows, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)


def header(f, ids, chromosome, end):
    f.write('##fileformat=VCFv4.2\n')
    f.write('##source=Predictotype_masked_panel_pilot\n')
    f.write(f'##contig=<ID={chromosome},length={end}>\n')
    f.write('##INFO=<ID=PR,Number=0,Type=Flag,Description="Provisional reference allele from PLINK A2">\n')
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')


def prepare(a, out):
    summary=json.loads((a.audit/'summary.json').read_text())
    data=Path(summary['reference_directory'])
    fam=[r.split() for r in (data/'arabidopsis_1001.fam').read_text().splitlines()]
    ids=[r[1] for r in fam]
    if len(set(ids))!=len(ids): raise ValueError('Duplicate FAM IDs')
    targets={r['sample'] for r in read_csv(a.audit/'target_FT10.csv')}
    eligible=sorted(set(ids)-targets)
    if len(eligible)<=a.holdout+10: raise ValueError('Insufficient reference samples')
    validation=sorted(random.Random(a.seed).sample(eligible,a.holdout))
    reference=sorted(set(eligible)-set(validation))
    idx={s:i for i,s in enumerate(ids)}
    ri=np.array([idx[s] for s in reference]);vi=np.array([idx[s] for s in validation])
    anchors={}
    for r in read_csv(a.audit/'marker_compatibility.csv'):
        if r['status']=='direct_candidate' and r['chromosome']==a.chromosome:
            anchors[(int(r['position']),r['reference_marker'])]=(r['reference_A1'],r['reference_A2'])
    variants=[];counts=Counter()
    with (data/'arabidopsis_1001.bim').open() as f:
        for j,line in enumerate(f):
            c,name,cm,p,a1,a2=line.split();p=int(p)
            if c==a.chromosome and a.start<=p<=a.end:
                variants.append((j,p,name,a1,a2));counts[p]+=1
    if not variants: raise ValueError('No region markers')
    variants.sort(key=lambda r:r[1])
    out.mkdir(parents=True,exist_ok=False)
    inputs=[data/('arabidopsis_1001.'+ext) for ext in ('bed','bim','fam')]
    inputs += [a.audit/'marker_compatibility.csv',a.audit/'target_FT10.csv']
    (out/'input_files.json').write_text(json.dumps([dict(path=str(f.resolve()),bytes=f.stat().st_size,mtime_ns=f.stat().st_mtime_ns) for f in inputs],indent=2)+'\n')
    shutil.copy2(__file__,out/Path(__file__).name)
    table(out/'samples.csv',[dict(sample=s,role='reference') for s in reference]+
        [dict(sample=s,role='validation') for s in validation],['sample','role'])
    # Neither AtPoly genotypes nor target phenotypes are used in this same-panel pilot.
    stride=(len(ids)+3)//4
    # Counts A1, assigning PLINK A2 as provisional VCF REF and A1 as ALT.
    decoded=np.array([2,-1,1,0],dtype=np.int8)
    positions=np.arange(len(ids));byte=positions//4;shift=2*(positions%4)
    gt=np.array(['0/0','0/1','1/1','./.'])
    truth=[];truth_meta=[];n_kept=n_anchors=0;qc=Counter()
    with (data/'arabidopsis_1001.bed').open('rb') as bed, \
         (out/'reference.unphased.vcf').open('w') as rf, (out/'target.masked.vcf').open('w') as tf:
        if bed.read(3)!=bytes([108,27,1]): raise ValueError('Expected SNP-major BED')
        header(rf,reference,a.chromosome,a.end);header(tf,validation,a.chromosome,a.end)
        for j,p,name,a1,a2 in variants:
            if counts[p]!=1 or len({a1,a2})!=2 or not {a1,a2}<=set('ACGT'):
                qc['duplicate_or_unsupported']+=1;continue
            bed.seek(3+j*stride);raw=bed.read(stride)
            if len(raw)!=stride: raise ValueError('Truncated BED')
            calls=decoded[(np.frombuffer(raw,dtype=np.uint8)[byte]>>shift)&3]
            ref=calls[ri];observed=ref[ref>=0]
            if not len(observed) or 1-len(observed)/len(ref)>a.max_missing:
                qc['reference_missingness']+=1;continue
            af=float(observed.mean()/2);maf=min(af,1-af)
            if maf<a.maf: qc['reference_maf']+=1;continue
            n_kept+=1
            prefix=f'{a.chromosome}\t{p}\t{name}\t{a2}\t{a1}\t.\tPASS\tPR\tGT\t'
            rf.write(prefix+'\t'.join(gt[ref])+'\n')
            is_anchor=(p,name) in anchors
            if is_anchor:
                if anchors[(p,name)]!=(a1,a2): raise ValueError('Audit/BIM alleles disagree')
                n_anchors+=1
                tf.write(prefix+'\t'.join(gt[calls[vi]])+'\n')
            elif a.start+a.buffer<=p<=a.end-a.buffer:
                truth.append(calls[vi].copy())
                truth_meta.append(dict(chromosome=a.chromosome,position=p,marker=name,
                    ref=a2,alt=a1,reference_af=af,reference_maf=maf))
    if n_anchors<20 or len(truth)<20: raise ValueError('Too few anchors or scoring sites; inspect region')
    np.savez_compressed(out/'hidden_truth.npz',dosage=np.stack(truth),samples=np.array(validation))
    table(out/'hidden_sites.csv',truth_meta,['chromosome','position','marker','ref','alt','reference_af','reference_maf'])
    # Explicit uniform-map approximation. Not an Arabidopsis empirical recombination map.
    with (out/'pilot.map').open('w') as f:
        for p in (a.start,a.end): f.write(f'{a.chromosome}\tpos{p}\t{p/1e6*a.cm_per_mb}\t{p}\n')
    config=dict(reference_samples=len(reference),validation_samples=len(validation),
        atpoly_ids_excluded=len(set(ids)&targets),chromosome=a.chromosome,start=a.start,end=a.end,
        score_start=a.start+a.buffer,score_end=a.end-a.buffer,seed=a.seed,maf=a.maf,
        max_missing=a.max_missing,reference_variants=n_kept,anchor_variants=n_anchors,
        hidden_scoring_variants=len(truth),qc_removed=dict(qc),ne=a.ne,cm_per_mb=a.cm_per_mb,
        audit=str(a.audit.resolve()),
        limitations=['Single region and split: feasibility only.',
          'Uniform genetic map is an approximation, not a measured Arabidopsis map.',
          'Local BED calls are pseudo-truth; upstream imputation history is unknown.',
          'Uses candidate AtPoly positions on held-out 1001 genotypes; does not validate actual cross-platform allele concordance.',
          'REF labels are provisional but identical between these internally generated files.',
          'Only exact target IDs excluded; aliases/near-duplicates require further review.'])
    (out/'settings.json').write_text(json.dumps(config,indent=2)+'\n')
    print(json.dumps(config,indent=2),flush=True)


def run_beagle(a,out):
    jar=a.jar.resolve()
    if not jar.is_file(): raise ValueError('Beagle JAR not found')
    java=shutil.which(a.java)
    if not java: raise ValueError('Java not found')
    settings=json.loads((out/'settings.json').read_text())
    common=[f'map={out/"pilot.map"}',f'ne={settings["ne"]}',
        f'seed={settings["seed"]}',f'nthreads={a.threads}']
    commands=[['gt='+str(out/'reference.unphased.vcf'),'out='+str(out/'reference.phased'),'impute=false'],
        ['gt='+str(out/'target.masked.vcf'),'ref='+str(out/'reference.phased.vcf.gz'),
         'out='+str(out/'imputed'),'impute=true','gp=true']]
    audit=dict(jar=str(jar),sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),commands=[])
    for label,args in zip(('phase_reference','impute'),commands):
        cmd=[java,f'-Xmx{a.memory_gb}g','-jar',str(jar)]+args+common
        audit['commands'].append(cmd)
        (out/'commands.json').write_text(json.dumps(audit,indent=2)+'\n')
        print('Running',label,flush=True)
        with (out/(label+'.console.log')).open('w') as f: subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)


def corr2(x,y):
    return float(np.corrcoef(x,y)[0,1]**2) if len(x)>1 and np.std(x)>0 and np.std(y)>0 else None


def score(out):
    saved=np.load(out/'hidden_truth.npz');truth=saved['dosage'];ids=list(saved['samples'])
    meta=list(read_csv(out/'hidden_sites.csv'))
    lookup={(r['chromosome'],int(r['position']),r['ref'],r['alt']):i for i,r in enumerate(meta)}
    seen=set();rows=[];totals=Counter();baseline=Counter()
    with gzip.open(out/'imputed.vcf.gz','rt') as f:
        order=None
        for line in f:
            if line.startswith('##'): continue
            r=line.rstrip().split('\t')
            if r[0]=='#CHROM':
                if len(set(r[9:]))!=len(ids) or set(r[9:])!=set(ids): raise ValueError('Prediction sample mismatch')
                order=[r[9:].index(s) for s in ids];continue
            if order is None: raise ValueError('Missing VCF header')
            key=(r[0],int(r[1]),r[3],r[4])
            if key not in lookup: continue
            i=lookup[key]
            if i in seen: raise ValueError('Duplicate prediction site')
            seen.add(i);fmt=r[8].split(':')
            if 'DS' not in fmt or 'GT' not in fmt: raise ValueError('Beagle output must include DS and GT')
            cells=[r[9+j].split(':') for j in order]
            ds=np.array([float(c[fmt.index('DS')]) for c in cells])
            if not np.all(np.isfinite(ds)) or np.any((ds<0)|(ds>2)): raise ValueError('Invalid DS')
            hard=[]
            for c in cells:
                g=c[fmt.index('GT')].replace('|','/').split('/')
                hard.append(sum(map(int,g)) if len(g)==2 and all(v in ('0','1') for v in g) else -1)
            hard=np.array(hard);y=truth[i];valid=y>=0;called=valid & (hard>=0)
            af=float(meta[i]['reference_af']);minor=y if af<=.5 else 2-y
            minor_calls=called & (minor>0)
            n=int(valid.sum());nc=int(called.sum());nm=int(minor_calls.sum())
            correct=int((hard[called]==y[called]).sum());mc=int((hard[minor_calls]==y[minor_calls]).sum())
            se=float(((ds[valid]-y[valid])**2).sum())
            totals.update(n=n,called=nc,correct=correct,minor_calls=nm,minor_correct=mc,se=se)
            major=0 if af<=.5 else 2
            baseline.update(correct=int((y[valid]==major).sum()),se=float(((y[valid]-2*af)**2).sum()))
            rows.append(dict(**meta[i],n=n,called=nc,dosage_r2=corr2(y[valid],ds[valid]),
                dosage_rmse=(se/n)**.5 if n else None,concordance=correct/nc if nc else None,
                minor_carrier_concordance=mc/nm if nm else None))
    table(out/'per_variant_accuracy.csv',rows,list(meta[0])+['n','called','dosage_r2','dosage_rmse','concordance','minor_carrier_concordance'])
    if len(seen)!=len(meta): raise ValueError(f'Only {len(seen)}/{len(meta)} scoring sites returned; inspect output before interpretation')
    if not totals['n'] or not totals['called']: raise ValueError('No evaluable genotypes')
    r2=[r['dosage_r2'] for r in rows if r['dosage_r2'] is not None]
    result=dict(hidden_sites=len(meta),evaluable_genotypes=totals['n'],
        hard_call_coverage=totals['called']/totals['n'],
        hard_call_concordance=totals['correct']/totals['called'],
        minor_allele_carrier_concordance=totals['minor_correct']/totals['minor_calls'] if totals['minor_calls'] else None,
        dosage_rmse=(totals['se']/totals['n'])**.5,
        mean_per_site_dosage_r2=float(np.mean(r2)) if r2 else None,
        sites_with_defined_r2=len(r2),
        reference_major_genotype_baseline_concordance=baseline['correct']/totals['n'],
        reference_mean_dosage_baseline_rmse=(baseline['se']/totals['n'])**.5)
    (out/'accuracy_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    bins=[]
    for lo,hi in ((0,.05),(.05,.1),(.1,.2),(.2,.500001)):
        z=[r for r in rows if lo<=float(r['reference_maf'])<hi]
        values=[r['dosage_r2'] for r in z if r['dosage_r2'] is not None]
        bins.append(dict(maf_lower=lo,maf_upper=min(hi,.5),sites=len(z),r2_sites=len(values),
            mean_dosage_r2=float(np.mean(values)) if values else None))
    table(out/'accuracy_by_reference_maf.csv',bins,list(bins[0]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',type=Path,default=BASE/'imputation-audit-20261209-160253')
    p.add_argument('--output',type=Path)
    p.add_argument('--jar',type=Path)
    p.add_argument('--java',default='java')
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--score-only',action='store_true')
    p.add_argument('--chromosome',default='1')
    p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=3000000)
    p.add_argument('--buffer',type=int,default=1000000)
    p.add_argument('--holdout',type=int,default=100);p.add_argument('--seed',type=int,default=123)
    p.add_argument('--maf',type=float,default=.01);p.add_argument('--max-missing',type=float,default=.05)
    p.add_argument('--ne',type=int,default=10000);p.add_argument('--cm-per-mb',type=float,default=1.0)
    p.add_argument('--threads',type=int,default=2);p.add_argument('--memory-gb',type=int,default=8)
    a=p.parse_args()
    if a.score_only:
        if not a.output:p.error('--score-only requires --output')
        score(a.output.resolve());return
    if not (a.start>=1 and a.end-a.start>2*a.buffer and a.buffer>=0 and a.holdout>=2 and
            0<a.maf<.5 and 0<=a.max_missing<1 and a.cm_per_mb>0 and a.ne>0 and a.threads>0 and a.memory_gb>0):
        p.error('Invalid region or controls')
    if not a.prepare_only and (not a.jar or not a.jar.is_file() or not shutil.which(a.java)):
        p.error('Provide --jar /path/to/beagle.jar and an available Java executable, or use --prepare-only')
    out=(a.output or a.audit.parent/('imputation-pilot-'+datetime.now().strftime('%Y%m%d-%H%M%S'))).resolve()
    print('Output directory:',out,flush=True)
    prepare(a,out)
    if not a.prepare_only:run_beagle(a,out);score(out)


if __name__=='__main__':main()
