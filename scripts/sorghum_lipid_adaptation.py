"""SAP additive lipid scores and a calibrated Lasky Qx/temperature pilot.

Qx is reported alongside a source-conditioned covariance extension. Geographic
country strata are provisional. Scores are not measured landrace phenotypes.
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

BASE=Path('/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1')


def read(p):return json.loads(Path(p).read_text())


def rows(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def atomic(p,obj):
    p=Path(p);tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');tmp.replace(p)


def table(p,data,fields=None):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)


def matrix(p,x):np.asarray(x,dtype='<f8').T.copy().tofile(p)


def stamp(p):
    p=Path(p);s=p.stat();return dict(path=str(p),bytes=s.st_size,mtime_ns=s.st_mtime_ns)


def checked(root):
    m=read(root/'manifest.json')
    for name,d in m['frozen'].items():
        if sha(root/name)!=d:raise ValueError('Changed frozen input '+name)
    for old in m['stamps']:
        if stamp(old['path'])!=old:raise ValueError('Changed upstream genotype file '+old['path'])
    return m


def freeze(a):
    if a.root.exists():raise FileExistsError('Preserve previous pilot; choose a fresh run root')
    validation=a.project/'sap-lipid-validation-v2';v=read(validation/'validation_complete.json')
    if not v['complete']:raise ValueError('SAP validation incomplete')
    gw=a.project/'lipid-gwas-v1'
    if not read(gw/'gwas_status.json')['complete']:raise ValueError('Reusable genotype caches incomplete')
    a.root.mkdir();(a.root/'code').mkdir();(a.root/'resources').mkdir();(a.root/'outcomes').mkdir()
    repo=Path(__file__).resolve().parents[1]
    for name in ('scripts/sorghum_lipid_adaptation.py','scripts/sorghum_lipid_adaptation.R',
                 'scripts/sorghum_lipid_gwas.R','scripts/sap_lipid_validation.py',
                 'scripts/slurm/sorghum_lipid_adaptation.sbatch','tests/check_sorghum_lipid_adaptation.py',
                 'tests/check_sorghum_lipid_adaptation.R'):
        d=a.root/'code'/name;d.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,d)
    shutil.copy2(a.environment,a.root/'environment.csv')
    shutil.copy2(gw/'sample_ids.json',a.root/'target_ids.json')
    tasks=[]
    for cond in ('CTL','LIN'):
        shutil.copy2(validation/f'{cond}_phenotypes.csv',a.root/f'{cond}_phenotypes.csv')
        for trait in [c for c in rows(a.root/f'{cond}_phenotypes.csv')[0] if c!='sample']:
            tasks.append(dict(task=len(tasks)+1,condition=cond,trait=trait,primary_priority=cond=='LIN' and trait=='Sum_FA'))
    if len(tasks)!=34:raise ValueError('Expected 34 class/trial outcomes')
    table(a.root/'tasks.csv',tasks)
    upstream=[validation/'sap_source.bed',validation/'sap_source.bim',validation/'sap_source.fam']
    upstream += [gw/'chromosomes'/str(c)/name for c in range(1,11) for name in ('genotypes.f32','markers.csv')]
    frozen={str(p.relative_to(a.root)):sha(p) for p in a.root.rglob('*') if p.is_file()}
    old=read(validation/'manifest.json')
    atomic(a.root/'manifest.json',dict(frozen=frozen,stamps=[stamp(p) for p in upstream],validation=str(validation),gwas_cache=str(gw),plink=old['plink'],
        controls=dict(seed=123,p_threshold=.005,source_maf=.01,max_missing=.05,ld_window_kb=200,ld_step=20,ld_r2=.2,
            source_pc_covariates=3,min_group_accessions=20,min_group_sites=10,min_score_loci=5,
            near_match_r=.98,near_match_rms=.15,null_replicates=999,validation_replicates=200,
            matched_replicates=999,svd_relative_tolerance=1e-6,primary_planned_tests=102),
        primary_tests=['conditional_qx_extension','BIO01','BIO06'],ordinary_qx_role='diagnostic',
        interpretation='Exploratory additive-score differentiation and climate association; not independent landrace phenotyping or proof of selection',
        limitations=['Country groups are geographic strata, not established panmictic populations.',
          'Input variants were ascertained in prefiltered SAP and imputed into Lasky using SAP as reference.',
          'Neutral reference markers are putative genome-wide background, not experimentally demonstrated neutral sites.',
          'Conditional Qx is a documented extension of population Qx using conditional covariance, not the published Qpc statistic.',
          'Pilot null simulations assume a fitted additive mixed model; calibration cannot establish validity under every genetic architecture.',
          'CTL and LIN differ in year, management and sampling age; contrasts are not causal treatment responses.']))


def pack_bed(G,path):
    # G is marker x sample, integer A1 counts with missing preserved.
    n=G.shape[1];nbyte=(n+3)//4
    with Path(path).open('wb') as f:
        f.write(b'\x6c\x1b\x01')
        for first in range(0,len(G),4096):
            x=G[first:first+4096];codes=np.ones((len(x),nbyte*4),dtype='uint8')
            codes[:,:n]=np.where(~np.isfinite(x),1,np.where(x==2,0,np.where(x==1,2,3)))
            packed=np.sum(codes.reshape(len(x),nbyte,4)<<np.array([0,2,4,6],dtype='uint8'),axis=2,dtype='uint8')
            f.write(packed.tobytes())


def prepare(a):
    m=checked(a.root);out=a.root/'genotypes'
    if out.exists():raise FileExistsError('Preserve incomplete genotype preparation')
    out.mkdir();ctrl=m['controls'];v=Path(m['validation']);gw=Path(m['gwas_cache'])
    ids=[l.split()[1] for l in (v/'sap_source.fam').read_text().splitlines()]
    target=read(a.root/'target_ids.json');markers=[];target_arrays=[]
    for c in range(1,11):
        folder=gw/'chromosomes'/str(c);mm=rows(folder/'markers.csv')
        raw=np.memmap(folder/'genotypes.f32',dtype='<f4',mode='r',shape=(len(mm),len(target)))
        target_arrays.append(np.asarray(raw).copy());markers+=mm
    T=np.vstack(target_arrays);del target_arrays
    wanted={(int(r['chromosome'].removeprefix('Chr')),int(r['position']),frozenset((r['ref'],r['alt']))):i for i,r in enumerate(markers)}
    if len(wanted)!=len(markers):raise ValueError('Duplicate candidate coordinate/alleles')
    width=(len(ids)+3)//4;n_variants=(v/'sap_source.bed').stat().st_size
    raw=np.memmap(v/'sap_source.bed',dtype='uint8',mode='r',offset=3,shape=((n_variants-3)//width,width))
    S=np.full((len(markers),len(ids)),np.nan,dtype='float32');found=set()
    from sap_lipid_validation import decode
    with (v/'sap_source.bim').open() as f:
        for i,line in enumerate(f):
            c,marker,cm,pos,a1,a2=line.split();key=(int(c),int(pos),frozenset((a1,a2)))
            if key not in wanted:continue
            j=wanted[key]
            if j in found:raise ValueError('Duplicate source marker mapping')
            g=decode(raw[i:i+1],len(ids))[0]
            S[j]=g if a1==markers[j]['alt'] else 2-g
            found.add(j)
    if len(found)!=len(markers):raise ValueError('Some target alleles absent from audited source BED')
    prefix=out/'source_candidates';pack_bed(S,str(prefix)+'.bed')
    Path(str(prefix)+'.fam').write_text(''.join(f'{s} {s} 0 0 0 -9\n' for s in ids))
    Path(str(prefix)+'.bim').write_text(''.join(f"{int(r['chromosome'].removeprefix('Chr'))}\t{r['marker']}\t0\t{r['position']}\t{r['alt']}\t{r['ref']}\n" for r in markers))
    with (out/'ld.console.log').open('w') as f:
        subprocess.run([m['plink'],'--bfile',str(prefix),'--maf','.05','--geno','.05','--indep-pairwise','200kb','20','.2',
            '--threads','4','--memory','16000','--chr-set','10','no-xy','--out',str(out/'ld')],check=True,stdout=f,stderr=subprocess.STDOUT)
    selected=set((out/'ld.prune.in').read_text().splitlines());keep=np.array([r['marker'] in selected for r in markers])
    S=S[keep];T=T[keep];markers=[r for r,k in zip(markers,keep) if k]
    # Select near-identical target/source candidates on genotype information only.
    mu=np.nanmean(S,axis=1);Sf=np.where(np.isfinite(S),S,mu[:,None]).astype(float);Tf=np.where(np.isfinite(T),T,mu[:,None]).astype(float)
    center=np.concatenate((Sf,Tf),axis=1).mean(axis=1)
    A=Sf-center[:,None];B=Tf-center[:,None];cross=A.T@B
    aa=(A*A).sum(axis=0);bb=(B*B).sum(axis=0)
    R=cross/np.sqrt(aa[:,None]*bb[None,:]);rms=np.sqrt(np.maximum(0,(aa[:,None]+bb[None,:]-2*cross)/len(markers)))
    close=(R>=ctrl['near_match_r'])&(rms<=ctrl['near_match_rms']);excluded=close.any(axis=0)
    matches=[]
    for j in np.where(excluded)[0]:
        for i in np.where(close[:,j])[0]:matches.append(dict(target=target[j],source=ids[i],genotype_correlation=float(R[i,j]),dosage_rms=float(rms[i,j])))
    table(out/'near_matches.csv',matches,['target','source','genotype_correlation','dosage_rms'])
    env={r['sample']:r for r in rows(a.root/'environment.csv')}
    if set(env)!=set(target):raise ValueError('Environment IDs do not exactly cover targets')
    eligible=[];group_rows=[]
    for country in sorted({r['country'] for r in env.values()}-{'','NA'}):
        idx=[j for j,s in enumerate(target) if not excluded[j] and env[s]['country']==country]
        sites={(env[target[j]]['longitude'],env[target[j]]['latitude']) for j in idx}
        include=len(idx)>=ctrl['min_group_accessions'] and len(sites)>=ctrl['min_group_sites']
        group_rows.append(dict(country=country,n_accessions=len(idx),n_sites=len(sites),included=include))
        if include:eligible.append((country,idx))
    if len(eligible)<5:raise ValueError('Fewer than five adequately sampled geographic groups')
    table(out/'group_audit.csv',group_rows)
    groups=[];W=np.zeros((len(eligible),len(target)))
    for i,(country,idx) in enumerate(eligible):
        bysite={}
        for j in idx:bysite.setdefault((env[target[j]]['longitude'],env[target[j]]['latitude']),[]).append(j)
        ts={k:[] for k in ('BIO01','BIO06')}
        for indices in bysite.values():
            for j in indices:W[i,j]=1/(len(bysite)*len(indices))
            for k in ts:
                vals=[float(env[target[j]][k]) for j in indices]
                if max(vals)-min(vals)>1e-5:raise ValueError('Temperature differs at identical coordinates')
                ts[k].append(float(np.mean(vals)))
        groups.append(dict(country=country,n_accessions=len(idx),n_sites=len(bysite),**{k:float(np.mean(z)) for k,z in ts.items()}))
    # Partition source-LD-pruned sites into effect discovery and drift reference.
    # Stratified by chromosome and SAP allele-frequency bin; no phenotypes used.
    buckets={};freq=np.nanmean(S,axis=1)/2
    for i,r in enumerate(markers):buckets.setdefault((r['chromosome'],int(freq[i]*20)),[]).append(i)
    role=np.zeros(len(markers),dtype='int8')
    for indices in buckets.values():
        indices.sort(key=lambda i:hashlib.sha256((markers[i]['marker']+':123').encode()).hexdigest())
        role[indices[::2]]=1
    if min(int((role==0).sum()),int((role==1).sum()))<1000:raise ValueError('Too few independent reference/discovery markers')
    np.save(out/'source.npy',S);np.save(out/'target.npy',T);np.save(out/'group_weights.npy',W);np.save(out/'roles.npy',role)
    table(out/'markers.csv',[dict(**r,role='discovery' if role[i] else 'drift_reference') for i,r in enumerate(markers)])
    table(out/'groups.csv',groups);atomic(out/'source_ids.json',ids);atomic(out/'excluded_target_ids.json',[s for s,k in zip(target,excluded) if k])
    atomic(out/'complete.json',dict(markers=len(markers),discovery_markers=int(role.sum()),drift_reference_markers=int((role==0).sum()),
        source_samples=len(ids),targets=len(target),near_match_exclusions=int(excluded.sum()),groups=len(groups),
        source_allele='VCF ALT; genotype copies 0/1/2, target ALT dosage',group_weighting='Equal collection-site weights; equal accession weights within each site',
        files={p.name:sha(p) for p in out.iterdir() if p.is_file() and p.suffix in ('.npy','.csv','.json')}))


def pinv_psd(A,tol=1e-6):
    d,U=np.linalg.eigh((A+A.T)/2);cut=max(float(d.max()),1e-12)*tol
    if d.min() < -max(1e-8,cut):raise ValueError('Covariance is not positive semidefinite')
    good=d>cut
    if not np.any(good):raise ValueError('Zero covariance rank')
    return (U[:,good]/d[good])@U[:,good].T,int(good.sum())


def condition(a):
    m=checked(a.root);g=a.root/'genotypes';done=read(g/'complete.json')
    for name,h in done['files'].items():
        if sha(g/name)!=h:raise ValueError('Changed genotype preparation '+name)
    cond=a.condition;out=a.root/cond
    if out.exists():raise FileExistsError('Preserve prior condition cache')
    out.mkdir();allids=read(g/'source_ids.json');targets=read(a.root/'target_ids.json')
    ph=rows(a.root/f'{cond}_phenotypes.csv');byid={r['sample']:r for r in ph};ids=[s for s in allids if s in byid]
    S=np.load(g/'source.npy')[:,[allids.index(s) for s in ids]].astype(float)
    T=np.load(g/'target.npy').astype(float);roles=np.load(g/'roles.npy');markers=rows(g/'markers.csv')
    valid=np.isfinite(S);mu=np.nanmean(S,axis=1);freq=mu/2
    ok=(1-valid.mean(axis=1)<=.05)&(np.minimum(freq,1-freq)>=.01)&(np.nanvar(S,axis=1)>1e-12)
    S=np.where(valid,S,mu[:,None]);T=np.where(np.isfinite(T),T,mu[:,None]);W=np.load(g/'group_weights.npy')
    excluded=set(read(g/'excluded_target_ids.json'));retained=np.array([s not in excluded for s in targets])
    grand=(S.sum(axis=1)+T[:,retained].sum(axis=1))/(2*(S.shape[1]+retained.sum()))
    ok &= (grand>.005)&(grand<.995)
    discovery=ok&(roles==1);background=ok&(roles==0)
    # Consistent combined-panel centering for both covariance and scores.
    Psource=S/2;Pgroup=(T@W.T)/2
    Zs=(Psource[background]-grand[background,None])/np.sqrt(grand[background,None]*(1-grand[background,None]))
    Zg=(Pgroup[background]-grand[background,None])/np.sqrt(grand[background,None]*(1-grand[background,None]))
    Fss=Zs.T@Zs/len(Zs);Fts=Zg.T@Zs/len(Zs);Ftt=Zg.T@Zg/len(Zs)
    inv,source_rank=pinv_psd(Fss,m['controls']['svd_relative_tolerance']);A=Fts@inv
    conditional=(Ftt-A@Fts.T);conditional=(conditional+conditional.T)/2
    ng=len(W);C=np.linalg.qr(np.ones((ng,1)),mode='complete')[0][:,1:].T
    Fu=C@Ftt@C.T;Fc=C@conditional@C.T
    Iu,ranku=pinv_psd(Fu);Ic,rankc=pinv_psd(Fc)
    if min(ranku,rankc)<ng-1:raise ValueError('Rank-deficient geographic contrasts; review required')
    Ds=2*(Psource[discovery]-grand[discovery,None]).T
    Dg=2*(Pgroup[discovery]-grand[discovery,None]).T
    Dcond=C@(Dg-A@Ds);Dordinary=C@Dg
    # The source association covariance is estimated from the disjoint reference set.
    p=freq[background];Z=(Psource[background]-p[:,None])/np.sqrt(p[:,None]*(1-p[:,None]))
    K=2*(Z.T@Z)/len(Z);eig,U=np.linalg.eigh((K+K.T)/2);eig=np.maximum(eig,0)
    X=np.column_stack((np.ones(len(ids)),U[:,-3:]));Q=np.linalg.qr(X,mode='complete')[0][:,X.shape[1]:]
    d,V=np.linalg.eigh(Q.T@K@Q);basis=Q@V;d=np.maximum(d,0)
    G=S[discovery].T;G-=G.mean(axis=0)
    B=G.T@basis;norms=(G*G).sum(axis=0)
    maprows=[r for r,k in zip(markers,discovery) if k]
    table(out/'markers.csv',maprows);table(out/'phenotypes.csv',[byid[s] for s in ids]);atomic(out/'source_ids.json',ids)
    groups=rows(g/'groups.csv');temp=np.array([[float(r[k]) for k in ('BIO01','BIO06')] for r in groups])
    for name,value in dict(B=B.T,basis=basis,eigenvalues=d,norms=norms,K=K,U=U,all_eigenvalues=eig,X=X,
        ordinary_design=Dordinary,conditional_design=Dcond,ordinary_inverse=Iu,conditional_inverse=Ic,
        group_dosages=(T[discovery]@W.T).T,source_dosages=S[discovery].T,
        target_dosages=T[discovery].T,contrast_temperature=C@temp,
        variance_factors=4*grand[discovery]*(1-grand[discovery]),source_frequency=freq[discovery]).items():
        matrix(out/(name+'.f64'),value)
    # Cache grouped uncertainty diagnostics without testing any lipid outcome.
    atomic(out/'design.json',dict(condition=cond,n_source=len(ids),n_target=len(targets),n_markers=int(discovery.sum()),n_reference=int(background.sum()),
        n_target_analyzed=int((W.sum(axis=0)>0).sum()),
        groups=ng,contrasts=ng-1,residual_rank=len(d),source_covariance_rank=source_rank,conditional_rank=rankc,
        ordinary_rank=ranku,source_conditioning_fraction=float(1-np.trace(Fc)/np.trace(Fu)),
        centering='Both covariances and genetic scores centered on the same source + non-near-match target grand allele frequency',
        files={p.name:sha(p) for p in out.iterdir() if p.is_file()}))


def bh(values,n):
    p=np.asarray(values,float);order=np.argsort(p);ranked=np.minimum.accumulate((p[order]*n/np.arange(1,len(p)+1))[::-1])[::-1]
    result=np.empty(len(p));result[order]=np.minimum(1,ranked);return result


def report(a):
    m=checked(a.root);allrows=[];summaries=[]
    for t in rows(a.root/'tasks.csv'):
        out=a.root/'outcomes'/t['task'];c=read(out/'complete.json')
        if c['manifest_sha256']!=sha(a.root/'manifest.json'):raise ValueError('Stale outcome checkpoint')
        for name,h in c['files'].items():
            if sha(out/name)!=h:raise ValueError('Changed outcome file')
        allrows+=rows(out/'tests.csv');summaries+=rows(out/'summary.csv')
    primary=[r for r in allrows if r['test'] in m['primary_tests'] and r['status']=='ok']
    p=[float(r['pipeline_empirical_p']) for r in primary];q=bh(p,m['controls']['primary_planned_tests']) if p else []
    for r,value in zip(primary,q):
        r['q_bh_planned_primary']=float(value);r['p_bonferroni_planned_primary']=min(1,float(r['pipeline_empirical_p'])*m['controls']['primary_planned_tests'])
    for r in allrows:
        r.setdefault('q_bh_planned_primary','');r.setdefault('p_bonferroni_planned_primary','')
        r.setdefault('matched_locus_status','ok');r.setdefault('matched_locus_reason','')
        r['inference_eligible']=r['status']=='ok' and r['calibration_pass']=='TRUE'
        r['interpretation']='Pilot; no selection claim without adequate null calibration and independent evidence'
    table(a.root/'all_tests.csv',allrows);table(a.root/'score_summary.csv',summaries)
    atomic(a.root/getattr(a,'completion_name','complete.json'),dict(complete=True,outcomes=len(summaries),test_rows=len(allrows),
        planned_primary_tests=m['controls']['primary_planned_tests'],successful_primary_tests=len(primary),
        primary_tests_passing_null_calibration=sum(r['calibration_pass']=='TRUE' for r in primary),
        output_sha256={name:sha(a.root/name) for name in ('all_tests.csv','score_summary.csv')},
        no_landrace_measured_lipids=True,no_predicted_score_gwas_run=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['freeze','prepare','condition','report'])
    p.add_argument('--root',required=True,type=Path);p.add_argument('--project',type=Path,default=BASE)
    p.add_argument('--environment',type=Path,default=BASE/'adaptation-inputs/matched_environment.csv')
    p.add_argument('--condition',choices=['CTL','LIN']);a=p.parse_args();globals()[a.action](a)
