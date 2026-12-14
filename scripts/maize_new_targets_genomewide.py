"""Prepare sparse targets and impute onto the frozen Ames reference marker space."""
import argparse,csv,gzip,json,os,subprocess,tempfile,zipfile,shutil,hashlib
from pathlib import Path
from collections import Counter
import numpy as np
BASE=Path('/share/maize/ntanduk/imputation')
CHUNKS=BASE/'Ames_Goodman/maize-genomewide-imputation/chunks'
LENGTHS=[307041717,244442276,235667834,246994605,223902240,174033170,182381542,181122637,159769782,150982314]
DNA={'A':'AA','C':'CC','G':'GG','T':'TT','R':'AG','Y':'CT','S':'CG','W':'AT','K':'GT','M':'AC'}
def rows(p):
 with p.open() as f:return list(csv.DictReader(f))
def write(p,records,fields):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(records)
def target_ids(target):
 if target=='nam':return [r['sample'] for r in rows(Path('audit/nam_samples.csv'))]
 return Path('audit/landrace_samples.txt').read_text().splitlines()
def prepare(task):
 dest=Path('sparse');dest.mkdir(exist_ok=True)
 if task==1:
  from maize_genomewide_imputation import stream_gt_subset
  ids=target_ids('nam');txt=dest/'nam.samples'
  txt.write_text('\n'.join(ids)+'\n')
  if (dest/'nam.done.json').exists():return
  proc=subprocess.Popen(['bcftools','view','-Ob','-o',str(dest/'nam.partial.bcf')],stdin=subprocess.PIPE)
  try:
   manifest=stream_gt_subset(BASE/'Ames_Goodman/ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz',ids,proc.stdin)
   proc.stdin.close()
   assert proc.wait()==0
  except BaseException:
   proc.kill();proc.wait();raise
  os.replace(dest/'nam.partial.bcf',dest/'nam.bcf')
  subprocess.run(['bcftools','index',str(dest/'nam.bcf')],check=True)
  (dest/'nam.done.json').write_text(json.dumps(manifest,indent=2))
  return
 c=task-1
 path=dest/f'landrace_chr{c}.bcf'
 if Path(str(path)+'.done.json').exists():return
 ids=target_ids('landrace')
 mapping={}
 with gzip.open('audit/landrace_v2_to_v4.tsv.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['chromosome']==str(c):mapping[r['marker']]=r
 counts=Counter(r['v4_position'] for r in mapping.values())
 mapping={k:r for k,r in mapping.items() if counts[r['v4_position']]==1}
 archive=Path('/rsstu/users/r/rrellan/sara/ZeaGEA/RomeroNavarro2017/dataverse_files')/f'AllZeaGBSv2.7_SEED_Beagle4_chr{c}.hmp.zip'
 tally=Counter()
 proc=subprocess.Popen(['bcftools','sort','-m','2G','-Ob','-o',str(path)+'.partial'],stdin=subprocess.PIPE,text=True)
 try:
  f=proc.stdin
  f.write(f'##fileformat=VCFv4.2\n##contig=<ID={c},length={LENGTHS[c-1]}>\n')
  f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Original archive calls remapped by verified GBS IDs">\n')
  f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')
  with zipfile.ZipFile(archive) as z:
   with z.open([x for x in z.namelist() if x.endswith('.hmp.txt')][0]) as source:
    h=source.readline().decode().rstrip().split('\t')[11:];lookup={x:i for i,x in enumerate(h)}
    ix=[lookup[x] for x in ids]
    for line in source:
     s=line.decode().rstrip().split('\t')
     r=mapping.get(s[0])
     if r is None:continue
     ref,alt=r['ref'],r['alt'];gt=[]
     for k in ix:
      token=s[11+k].upper();call=DNA.get(token,token)
      if len(call)==2 and set(call)<={ref,alt}:gt.append(('0/0','0/1','1/1')[call.count(alt)])
      else:gt.append('./.');tally['missing_or_unsupported_calls']+=1
     f.write(f"{c}\t{r['v4_position']}\t{s[0]}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t"+'\t'.join(gt)+'\n')
     tally['markers']+=1
  f.close();assert proc.wait()==0
 except BaseException:
  proc.kill();proc.wait();raise
 assert tally['markers']>0
 os.replace(str(path)+'.partial',path)
 subprocess.run(['bcftools','index',str(path)],check=True)
 Path(str(path)+'.done.json').write_text(json.dumps(dict(tally,samples=len(ids)),indent=2))
def impute(task):
 target='nam' if task<=10 else 'landrace'
 c=(task-1)%10+1
 ids=target_ids(target)
 dest=Path('genomewide')/target/str(c);dest.mkdir(parents=True,exist_ok=True)
 if (dest/'done.json').exists():return
 candidates=[dict(r,source_index=i) for i,r in enumerate(rows(BASE/'maize-panel-417/markers.csv')) if r['chromosome']==str(c)]
 regions=[r for r in rows(BASE/'maize-panel-417/regions.csv') if r['chromosome']==str(c) and r['status']=='ok']
 sparse=Path('sparse/nam.bcf') if target=='nam' else Path(f'sparse/landrace_chr{c}.bcf')
 kept=[];qc=[];counts=Counter()
 with (dest/'matrix.partial.f32').open('wb') as binary:
  for core in regions:
   refdir=CHUNKS/core['directory'];ref=refdir/'reference.phased.vcf.gz'
   expected={int(r['position']):r for r in candidates if int(core['core_start'])<=int(r['position'])<=int(core['core_end'])}
   if not expected:continue
   bounds=[];alleles={};refids=None
   with gzip.open(ref,'rt') as f:
    for line in f:
     if line.startswith('#CHROM'):refids=line.rstrip().split('\t')[9:]
     if line.startswith('#'):continue
     s=line.split('\t',5)
     bounds.append(int(s[1]));alleles[int(s[1])]=(s[3],s[4])
   assert not set(ids)&set(refids)
   with tempfile.TemporaryDirectory(prefix='work-',dir=dest) as work:
    work=Path(work)
    vc=work/'target.vcf'
    process=subprocess.Popen(['bcftools','view','-Ov','-r',f'{c}:{min(bounds)}-{max(bounds)}',str(sparse)],stdout=subprocess.PIPE,text=True)
    anchors=0
    with vc.open('w') as f:
     f.write(f'##fileformat=VCFv4.2\n##contig=<ID={c},length={LENGTHS[c-1]}>\n')
     f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Compatible target calls">\n')
     f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')
     for line in process.stdout:
      if line.startswith('#CHROM'):assert line.rstrip().split('\t')[9:]==ids
      if line.startswith('#'):continue
      s=line.rstrip().split('\t');pos=int(s[1])
      if pos not in alleles:continue
      refa,alta=alleles[pos]
      if len(refa)!=1 or len(alta)!=1 or {refa,alta} in ({'A','T'},{'C','G'}) or {s[3],s[4]}!={refa,alta}:continue
      j=s[8].split(':').index('GT');calls=[]
      for cell in s[9:]:
       gt=cell.split(':')[j].replace('|','/').split('/')
       if len(gt)!=2 or any(v not in ('0','1') for v in gt):calls.append('./.')
       else:
        d=sum(map(int,gt));calls.append(('0/0','0/1','1/1')[d if s[4]==alta else 2-d])
      if sum(x!='./.' for x in calls)/len(ids)<.1:continue
      f.write(f'{c}\t{pos}\t{c}:{pos}\t{refa}\t{alta}\t.\tPASS\t.\tGT\t'+'\t'.join(calls)+'\n')
      anchors+=1
    assert process.wait()==0
    if not anchors:
     counts['cores_without_anchors']+=1
     qc.extend(dict(marker=r['marker'],reason='no_regional_anchors',DR2='') for r in expected.values())
     continue
    cmd=['java','-Xmx12g','-jar',str(BASE/'software/beagle.27Feb25.75f.jar'),
      'gt='+str(vc),'ref='+str(ref),'out='+str(work/'imputed'),'impute=true','gp=false',
      'map='+str(refdir/'region.map'),'ne=100000','seed=123','nthreads=4']
    with (dest/(core['directory']+'.console.log')).open('w') as log:
     subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    seen=set()
    with gzip.open(work/'imputed.vcf.gz','rt') as f:
     for line in f:
      if line.startswith('#CHROM'):assert line.rstrip().split('\t')[9:]==ids
      if line.startswith('#'):continue
      s=line.rstrip().split('\t');pos=int(s[1])
      if pos not in expected:continue
      assert pos not in seen;seen.add(pos);r=expected[pos]
      assert {s[3],s[4]}=={r['ref'],r['alt']}
      info=dict(x.split('=',1) for x in s[7].split(';') if '=' in x)
      dr=float(info.get('DR2','nan'))
      reason='low_or_missing_DR2'
      if np.isfinite(dr) and dr>=.8:
       j=s[8].split(':').index('DS')
       d=np.array([np.nan if x.split(':')[j]=='.' else float(x.split(':')[j]) for x in s[9:]],dtype='<f4')
       assert len(d)==len(ids) and np.all(np.isnan(d)|((d>=0)&(d<=2)))
       if s[4]!=r['alt']:d=2-d
       reason='target_missingness'
       if np.isnan(d).mean()<=.05:
        d.tofile(binary);kept.append(dict(r,target_DR2=dr));reason='kept'
      qc.append(dict(marker=r['marker'],reason=reason,DR2=dr))
    assert seen==set(expected),'Frozen reference is missing source candidate sites'
    counts['processed_cores']+=1
    print(target,c,core['directory'],'anchors',anchors,'retained',len(kept),flush=True)
 os.replace(dest/'matrix.partial.f32',dest/'matrix.f32')
 write(dest/'markers.csv',kept,list(candidates[0])+['target_DR2'])
 write(dest/'quality.csv',qc,['marker','reason','DR2'])
 (dest/'samples.json').write_text(json.dumps(ids))
 (dest/'done.json').write_text(json.dumps(dict(counts,markers=len(kept),samples=len(ids),target=target),indent=2))
def combine(target=None):
 for target in ([target] if target else ('nam','landrace')):
  dest=Path('genomewide')/target;records=[];ids=target_ids(target)
  with (dest/'matrix.partial.f32').open('wb') as output:
   for c in range(1,11):
    d=dest/str(c);meta=json.loads((d/'done.json').read_text())
    assert meta['samples']==len(ids) and json.loads((d/'samples.json').read_text())==ids
    assert (d/'matrix.f32').stat().st_size==4*len(ids)*meta['markers']
    records.extend(rows(d/'markers.csv'))
    with (d/'matrix.f32').open('rb') as f:shutil.copyfileobj(f,output)
  assert records and len({r['marker'] for r in records})==len(records)
  os.replace(dest/'matrix.partial.f32',dest/'matrix.f32')
  write(dest/'markers.csv',records,list(records[0]))
  (dest/'samples.json').write_text(json.dumps(ids))
  (dest/'summary.json').write_text(json.dumps(dict(samples=len(ids),markers=len(records),
    selection='Frozen source-LD candidate markers with target DR2>=0.8 and target missingness<=0.05',
    note='Source models are refitted separately on each target-compatible panel, without target phenotypes.',
    allele_coding='Dosage of ALT in frozen source marker file',
    provenance='Original landrace archive calls had already been imputed; no accuracy at untyped sites measured.'),indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('action',choices=['prepare','impute','combine']);p.add_argument('task',nargs='?',type=int)
 p.add_argument('--target',choices=['nam','landrace'])
 a=p.parse_args()
 if a.action=='prepare':assert a.task in range(1,12);prepare(a.task)
 elif a.action=='impute':assert a.task in range(1,21);impute(a.task)
 else:combine(a.target)
