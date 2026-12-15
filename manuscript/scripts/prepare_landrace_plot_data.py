"""Reduce saved full landrace scans to plotting columns; no significance filtering."""
import csv,gzip,hashlib,json,io
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
LOCAL=ROOT/'sorghum-lipids-work/figure-associations'
OUT=ROOT/'manuscript/data/figures'
models=['rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn']
def sha(p,kind='sha256'):
 h=hashlib.new(kind)
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
sources=[];counts={};configs=[]
for crop in ('maize','sorghum'):
 name='maize_landrace_ft_manhattan' if crop=='maize' else 'sorghum_landrace_pc_manhattan'
 if crop=='sorghum':
  with (ROOT/'result/sorghum_lipid_gwas/gwas/full_association_files.csv').open() as f:
   inventory=[r for r in csv.DictReader(f) if r['condition']=='LIN' and '/sum_PC/' in r['relative_path']]
  paths={r['model']:(LOCAL/'sorghum'/r['relative_path'],r) for r in inventory}
 else:paths={m:(LOCAL/'maize'/(m+'_associations.csv'),None) for m in models}
 dest=OUT/(name+'.csv.gz');n=0
 with dest.open('wb') as raw,gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0,compresslevel=9) as compressed,io.TextIOWrapper(compressed) as z:
  w=csv.DictWriter(z,fieldnames=['model','chromosome','position','p_value'],lineterminator='\n');w.writeheader()
  for model,(p,spec) in paths.items():
   if spec and sha(p,'md5')!=spec['md5']:raise ValueError('Original full-scan checksum differs')
   sources.append(dict(crop=crop,model=model,original_file=str(p.relative_to(ROOT)),sha256=sha(p)))
   opener=gzip.open if p.suffix=='.gz' else open;k=0
   with opener(p,'rt') as f:
    for r in csv.DictReader(f,delimiter='\t' if crop=='sorghum' else ','):
     chromosome=str(int(r['chromosome'].removeprefix('Chr')))
     assert 0<=float(r['p_value'])<=1
     w.writerow(dict(model=model,chromosome=chromosome,position=r['position'],p_value=r['p_value']));n+=1;k+=1
   assert k==(217316 if crop=='sorghum' else 30774)
 counts[name]=n
 summary='docs/results/landrace_dta_gwas/summary.csv' if crop=='maize' else 'result/sorghum_lipid_gwas/gwas/gwas_summary.csv'
 configs.append(dict(name=name,association=str(dest.relative_to(ROOT)),summary=summary,chromosomes='',trait='',
  tests=9*30774 if crop=='maize' else 598488264,wide=False,observed=False,paired=False,
  crop=crop,cap=50 if crop=='sorghum' else 0))
(OUT/'landrace_gwas.json').write_text(json.dumps(configs,indent=2)+'\n')
(OUT/'landrace_sources.json').write_text(json.dumps(dict(original_sources=sources,rows=counts,
 note='All original markers retained; no GWAS rerun. Sorghum logp above 50 is visibly capped with triangles; original p-values retained.'),indent=2)+'\n')
print(counts)
