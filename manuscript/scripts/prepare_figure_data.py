"""Freeze saved figure inputs and provenance; never train or run GWAS."""
import csv,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'manuscript/data/figures'
OUT.mkdir(parents=True,exist_ok=True)
sources={};plots=[];gwas=[]
def read(name):
 p=ROOT/name;sources[name]=hashlib.sha256(p.read_bytes()).hexdigest()
 with p.open() as f:return list(csv.DictReader(f))
def save(name,rows):
 with (OUT/(name+'.csv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def correlation(name,rows,repeated=False):
 rows=[r for r in rows if r['model']!='source_mean']
 data=[dict(model=r['model'],correlation=r.get('correlation_mean',r.get('correlation','')),sd=r.get('correlation_sd','') if repeated else '') for r in rows]
 save(name,data);plots.append(dict(name=name,repeated=repeated))
bench=read('docs/results/benchmark_summary.csv')
for species in ('Maize','Wheat','Rice','Arabidopsis'):
 correlation(species.lower()+'_benchmark',[r for r in bench if r['dataset']==species and r['selection']=='all'],True)
d=read('docs/results/ft10_transfer/summary.csv')
for selection in ('ld','gwas'):correlation('ft10_transfer_'+selection,[r for r in d if r['selection']==selection])
correlation('cl_transfer_ld',[r for r in read('docs/results/cl_ld/summary.csv') if r['selection']=='ld'])
d=read('docs/results/stomatal_transfer/prediction_summary.csv')
for trait in ('d13c','stomatal_density','stomatal_size'):correlation(trait+'_transfer_prediction',[r for r in d if r['trait']==trait])
correlation('raffinose_32c_transfer_prediction',read('docs/results/raffinose_32c/prediction_summary.csv'))
correlation('maize_dta_prediction',read('docs/results/maize_dta_gwas/metrics.csv'))
correlation('maize_transfer_regional',read('docs/results/maize_transfer/prediction_summary.csv'))
def scan(name,association,summary,chromosomes,trait='',paired=False,wide=False,observed=False):
 counts=read(summary)
 if trait:counts=[r for r in counts if r['trait']==trait]
 if wide:counts=[r for r in counts if (r['model']=='observed')==observed]
 if paired:tests=int(counts[0]['n_snps'])
 else:tests=sum(int(r.get('n_snps',0)) for r in counts)
 if wide:tests=85798*(1 if observed else 9)
 for path in (association,chromosomes):
  if path:sources[path]=hashlib.sha256((ROOT/path).read_bytes()).hexdigest()
 gwas.append(dict(name=name,association=association,summary=summary,chromosomes=chromosomes,trait=trait,
                  tests=tests,wide=wide,observed=observed,paired=paired))
scan('cl_score_manhattan','docs/results/cl_score_review/score_associations.csv.gz','docs/results/cl_score_review/scores_summary.csv','docs/results/cl_score_review/chromosomes.csv')
scan('cl_paired_manhattan','docs/results/cl_score_review/paired_associations.csv.gz','docs/results/cl_score_review/paired_comparison_summary.csv','docs/results/cl_score_review/chromosomes.csv',paired=True)
for trait in ('d13c','stomatal_density','stomatal_size'):
 scan(trait+'_score_manhattan','docs/results/stomatal_transfer/'+trait+'_associations.csv.gz','docs/results/stomatal_transfer/gwas_summary.csv','docs/results/stomatal_transfer/chromosomes.csv',trait)
scan('raffinose_32c_score_manhattan','docs/results/raffinose_32c/score_associations.csv.gz','docs/results/raffinose_32c/gwas_summary.csv','docs/results/raffinose_32c/chromosomes.csv')
for observed in (False,True):
 scan('maize_dta_'+('observed_' if observed else '')+'manhattan','docs/results/maize_dta_gwas/scan_pvalues.csv.gz','docs/results/maize_dta_gwas/summary.csv','',wide=True,observed=observed)
for path in ('docs/results/stomatal_transfer/measured_phenotypes.csv','docs/results/stomatal_transfer/measured_correlations.csv'):read(path)
if (OUT/'landrace_gwas.json').exists():
 for cfg in json.loads((OUT/'landrace_gwas.json').read_text()):
  sources[cfg['association']]=hashlib.sha256((ROOT/cfg['association']).read_bytes()).hexdigest()
  sources[cfg['summary']]=hashlib.sha256((ROOT/cfg['summary']).read_bytes()).hexdigest()
  gwas.append(cfg)
(OUT/'manifest.json').write_text(json.dumps(dict(correlations=plots,gwas=gwas,sources_sha256=sources,
 background='All saved points, no thinning; grey below original Bonferroni threshold; models colored above',
 uncertainty='Five-split SD only for repeated holdouts; none invented for external cohorts',
 full_association_location='Canonical repository CSV.gz files are referenced, not duplicated',models_fitted=False),indent=2)+'\n')
print('Prepared',len(plots),'correlation datasets and',len(gwas),'GWAS figure specifications.')
