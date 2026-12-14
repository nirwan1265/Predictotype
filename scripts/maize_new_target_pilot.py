"""Regional target imputation pilot. Uses no target phenotype values."""
from pathlib import Path
import argparse,csv,gzip,json,math,random,shutil,subprocess,zipfile
import numpy as np
BASE=Path('/share/maize/ntanduk/imputation')
REGION=BASE/'Ames_Goodman/maize-genomewide-imputation/chunks/chr1_1_5000000'
DNA={'A':'AA','C':'CC','G':'GG','T':'TT','R':'AG','Y':'CT','S':'CG','W':'AT','K':'GT','M':'AC'}
def readcsv(p):
 with p.open() as f:return list(csv.DictReader(f))
def main(a):
 audit=Path('audit')
 report=json.loads((audit/'summary.json').read_text())
 assert report['landrace_target_samples']==3539
 rng=random.Random(123)
 if a.target=='nam':
  candidates=readcsv(audit/'nam_samples.csv')
  ids=sorted(r['sample'] for r in candidates)
 else:ids=(audit/'landrace_samples.txt').read_text().splitlines()
 ids=sorted(rng.sample(ids,min(a.samples,len(ids))))
 out=Path(f'pilot-{a.target}')
 out.mkdir(exist_ok=False)
 ref=REGION/'reference.phased.vcf.gz'
 records={};reference_ids=None
 with gzip.open(ref,'rt') as f:
  for line in f:
   if line.startswith('#CHROM'):reference_ids=line.rstrip().split('\t')[9:]
   if line.startswith('#'):continue
   s=line.rstrip().split('\t')
   assert s[0]=='1' and len(s[3])==len(s[4])==1
   doses=np.array([sum(map(int,g.split(':')[0].split('|'))) for g in s[9:]],float)
   assert np.isfinite(doses).all()
   records[int(s[1])]=(s[3],s[4],float(doses.mean()),int(np.bincount(doses.astype(int),minlength=3).argmax()))
 assert not set(ids)&set(reference_ids)
 anchors={}
 if a.target=='nam':
  raw=BASE/'Ames_Goodman/ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz'
  with gzip.open(raw,'rt') as f:
   for line in f:
    if line.startswith('#CHROM'):
     h=line.rstrip().split('\t')[9:];lookup={x:i for i,x in enumerate(h)};ix=[lookup[x] for x in ids]
    if line.startswith('#'):continue
    s=line.rstrip().split('\t')
    if s[0]!='1' or int(s[1])>6000000:break
    pos=int(s[1])
    if pos not in records:continue
    refa,alta,*_=records[pos]
    if {s[3],s[4]}!={refa,alta} or {refa,alta} in ({'A','T'},{'C','G'}):continue
    fmt=s[8].split(':');j=fmt.index('GT')
    values=[]
    for k in ix:
     gt=s[9+k].split(':')[j].replace('|','/').split('/')
     if len(gt)!=2 or any(g not in ('0','1') for g in gt):values.append(np.nan)
     else:
      dose=sum(map(int,gt));values.append(dose if s[4]==alta else 2-dose)
    if pos in anchors:raise ValueError('Duplicate target anchor')
    anchors[pos]=np.array(values,float)
 else:
  mapping={}
  with gzip.open(audit/'landrace_v2_to_v4.tsv.gz','rt') as f:
   for r in csv.DictReader(f,delimiter='\t'):
    if r['chromosome']=='1' and int(r['v4_position']) in records:mapping[r['marker']]=int(r['v4_position'])
  path=Path('/rsstu/users/r/rrellan/sara/ZeaGEA/RomeroNavarro2017/dataverse_files/AllZeaGBSv2.7_SEED_Beagle4_chr1.hmp.zip')
  with zipfile.ZipFile(path) as z:
   with z.open([x for x in z.namelist() if x.endswith('.hmp.txt')][0]) as f:
    h=f.readline().decode().rstrip().split('\t')[11:]
    lookup={x:i for i,x in enumerate(h)};ix=[lookup[x] for x in ids]
    for line in f:
     s=line.decode().rstrip().split('\t')
     if s[0] not in mapping:continue
     pos=mapping[s[0]]
     refa,alta,*_=records[pos]
     values=[]
     for k in ix:
      token=s[11+k].upper()
      call=DNA.get(token,token)
      values.append(float(call.count(alta)) if len(call)==2 and set(call)<={refa,alta} else np.nan)
     if pos in anchors:raise ValueError('Duplicate remapped coordinate')
     anchors[pos]=np.array(values,float)
 # Require informative target coverage, without converting missing calls to REF.
 anchors={p:v for p,v in anchors.items() if np.isfinite(v).mean()>=.1}
 center=sorted(p for p in anchors if 1000001<=p<=5000000)
 assert len(center)>=20,'Too few anchors for this pilot region'
 hidden=set(rng.sample(center,max(2,round(.1*len(center)))))
 with (out/'target.masked.vcf').open('w') as f:
  f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=307041717>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Diploid genotype">\n')
  f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')
  for pos in sorted(set(anchors)-hidden):
   refa,alta,*_=records[pos]
   calls=['./.' if not np.isfinite(x) else ('0/0','0/1','1/1')[int(x)] for x in anchors[pos]]
   f.write(f'1\t{pos}\t1:{pos}\t{refa}\t{alta}\t.\tPASS\t.\tGT\t'+'\t'.join(calls)+'\n')
 settings=dict(target=a.target,samples=len(ids),sample_ids=ids,reference_samples=len(reference_ids),
   reference_variants=len(records),observed_compatible_anchors=len(anchors),masked_anchors=len(hidden),
   score_start=1000001,score_end=5000000,seed=123,ne=100000,reference=str(ref),
   map=str(REGION/'region.map'),masked_positions=sorted(hidden),
   limitations=['Regional pilot, random target subset, no phenotype models.',
    'Masked calls are source-file pseudo-truth; original calls may have been imputed upstream.',
    'Accuracy at masked observed anchors does not establish accuracy at untyped sites.',
    'Uniform genetic-map approximation and Goodman reference retained from Ames workflow.',
    'Unique GBS ID and allele remapping is not general coordinate liftover.',
    'Exact sample IDs checked; aliases and genotype duplicates remain unresolved.'])
 (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
 shutil.copyfile(REGION/'region.map',out/'region.map')
 cmd=['java','-Xmx12g','-jar',str(BASE/'software/beagle.27Feb25.75f.jar'),
   'gt='+str(out/'target.masked.vcf'),'ref='+str(ref),'out='+str(out/'imputed'),
   'impute=true','gp=true','map='+str(out/'region.map'),'ne=100000','seed=123','nthreads=4']
 (out/'command.json').write_text(json.dumps(cmd,indent=2))
 with (out/'console.log').open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
 truth=[];dosage=[];calls=[];base=[];basegt=[];r2=[];quality=[];carrier=[]
 with gzip.open(out/'imputed.vcf.gz','rt') as f:
  for line in f:
   if line.startswith('#CHROM'):assert line.rstrip().split('\t')[9:]==ids
   if line.startswith('#'):continue
   s=line.rstrip().split('\t');pos=int(s[1])
   if pos not in anchors:
    info=dict(x.split('=',1) for x in s[7].split(';') if '=' in x)
    if 'DR2' in info:quality.append(float(info['DR2']))
   if pos not in hidden:continue
   fmt=s[8].split(':');di=fmt.index('DS');gi=fmt.index('GT')
   obs=anchors[pos];known=np.isfinite(obs)
   ds=np.array([float(g.split(':')[di]) for g in s[9:]])
   gt=np.array([sum(map(int,g.split(':')[gi].replace('|','/').split('/'))) for g in s[9:]])
   truth.extend(obs[known]);dosage.extend(ds[known]);calls.extend(gt[known])
   base.extend([records[pos][2]]*sum(known));basegt.extend([records[pos][3]]*sum(known))
   carrier.extend((obs[known]>0 if records[pos][2]<=1 else obs[known]<2).tolist())
   if sum(known)>1 and np.std(obs[known])>0 and np.std(ds[known])>0:r2.append(float(np.corrcoef(obs[known],ds[known])[0,1]**2))
 t=np.array(truth);d=np.array(dosage);g=np.array(calls)
 assert len(t)>0
 result=dict(masked_sites=len(hidden),evaluable_genotypes=len(t),concordance=float(np.mean(t==g)),
   dosage_rmse=float(np.sqrt(np.mean((t-d)**2))),
   minor_allele_carrier_concordance=float(np.mean((t==g)[np.array(carrier,bool)])) if any(carrier) else None,mean_per_site_dosage_r2=float(np.mean(r2)) if r2 else None,
   sites_with_defined_r2=len(r2),reference_major_genotype_concordance=float(np.mean(t==basegt)),
   reference_mean_dosage_rmse=float(np.sqrt(np.mean((t-base)**2))),
   previously_untyped_sites_with_DR2=len(quality),median_estimated_untyped_DR2=float(np.median(quality)),
   untyped_DR2_ge_08=sum(q>=.8 for q in quality),empirical_untyped_accuracy=None)
 (out/'accuracy.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('target',choices=['nam','landrace'])
 p.add_argument('--samples',type=int,default=300)
 a=p.parse_args();assert a.samples>=20
 main(a)
