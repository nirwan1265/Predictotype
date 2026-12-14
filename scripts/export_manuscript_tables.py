"""Regenerate completed-study manuscript tables without fitting models."""
import csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'manuscript/tables'
out.mkdir(exist_ok=True)
def read(p): return list(csv.DictReader(open(root/p)))
def esc(x): return str(x).replace('_',r'\_').replace('&',r'\&')
def save(name,rows,cols):
 with open(out/(name+'.csv'),'w') as f:
  w=csv.DictWriter(f,fieldnames=cols,lineterminator="\n");w.writeheader();w.writerows(rows)
 with open(out/(name+'.tex'),'w') as f:
  for r in rows:f.write(' & '.join(esc(r[c]) for c in cols)+r' \\'+'\n')
a=read('docs/results/benchmark_summary.csv')
rows=[]
for species in ['Arabidopsis','Maize','Rice','Wheat']:
 z=[r for r in a if r['dataset']==species and r['selection']=='all']
 for r in sorted(z,key=lambda r:-float(r['correlation_mean'])):
  rows.append(dict(species=species,model=r['model'],r=f"{float(r['correlation_mean']):.3f}",sd=f"{float(r['correlation_sd']):.3f}",rmse=f"{float(r['rmse_mean']):.3f}",mae=f"{float(r['mae_mean']):.3f}"))
save('within_panel',rows,['species','model','r','sd','rmse','mae'])
# Short comparison table, same models across all four experiments.
rows=[]
for m in ['rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn']:
 r={'model':m}
 for sp in ['Arabidopsis','Maize','Rice','Wheat']:
  z=[x for x in a if x['dataset']==sp and x['selection']=='all' and x['model']==m]
  r[sp]=f"{float(z[0]['correlation_mean']):.3f}" if z else '--'
 rows.append(r)
save('within_panel_compact',rows,['model','Arabidopsis','Maize','Rice','Wheat'])
rows=[]
for label,path in [('DTA','docs/results/maize_dta_gwas/metrics.csv'),('Grain P','docs/results/maize_phosphorus_gwas/metrics.csv')]:
 for x in read(path):
  if x['model'] in ['constrained','source_mean']:continue
  rows.append(dict(trait=label,model=x['model'],n=x['n'],r=f"{float(x['correlation']):.3f}",rmse=f"{float(x['rmse']):.2f}",mae=f"{float(x['mae']):.2f}",bias=f"{float(x['bias']):.2f}"))
save('maize_transfer',rows,['trait','model','n','r','rmse','mae','bias'])


# Additional completed transfer experiments.
rows=[]
best=[]
hits={}
resources=[]
for trait in ['Zn','Fe','Mg','Mn','PH']:
 path=f'docs/results/maize_extension/runs/{trait}'
 metrics=read(path+'/metrics.csv')
 z=[r for r in metrics if r['model']!='source_mean']
 winner=max(z,key=lambda r:float(r['correlation']))
 for r in z:
  rows.append(dict(trait=trait,model=r['model'],n_train=r['n_train'],n=r['n'],n_snps=r['n_snps'],
    r=f"{float(r['correlation']):.3f}",rmse=f"{float(r['rmse']):.3f}",mae=f"{float(r['mae']):.3f}",bias=f"{float(r['bias']):.3f}"))
 best.append(dict(trait=trait,n_train=winner['n_train'],n=winner['n'],n_snps=winner['n_snps'],
   model=winner['model'],r=f"{float(winner['correlation']):.3f}",rmse=f"{float(winner['rmse']):.3f}"))
 hits[trait]={r['model']:r['primary_hits'] for r in read(path+'/gwas/summary.csv')}
 resources.extend(read(path+'/resource_summary.csv'))
save('additional_maize_transfer',rows,list(rows[0]))
save('additional_maize_best',best,list(best[0]))
save('additional_maize_gwas',[dict(model=m,**{t:hits[t][m] for t in hits}) for m in hits['Zn']],
     ['model','Zn','Fe','Mg','Mn','PH'])
with (out/'resource_measurements.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(resources[0]),lineterminator="\n");w.writeheader();w.writerows(resources)
summary=[]
for m in dict.fromkeys(r['model'] for r in resources):
 z=[r for r in resources if r['model']==m]
 get=lambda key:[float(r[key]) for r in z]
 summary.append(dict(model=m,fit_min=f"{min(get('elapsed_seconds'))/60:.2f}",
    fit_max=f"{max(get('elapsed_seconds'))/60:.2f}",
    peak_min=f"{min(get('process_peak_rss_mib'))/1024:.2f}",
    peak_max=f"{max(get('process_peak_rss_mib'))/1024:.2f}"))
save('resources',summary,['model','fit_min','fit_max','peak_min','peak_max'])

# Completed blind DTA transfer to NAM and the Romero Navarro landrace panel.
rows=[]
for r in read('docs/results/maize_new_target_predictions/predictions/nam/evaluation_metrics.csv'):
 rows.append(dict(model=r['model'],n=r['n'],r=f"{float(r['correlation']):.3f}",
   rmse=f"{float(r['rmse']):.2f}",mae=f"{float(r['mae']):.2f}",bias=f"{float(r['bias']):.2f}"))
save('nam_dta_transfer',rows,['model','n','r','rmse','mae','bias'])
nam={r['model']:r for r in read('docs/results/nam_dta_gwas/summary.csv')}
land={r['model']:r for r in read('docs/results/landrace_dta_gwas/summary.csv')}
matches={r['model']:r for r in read('docs/results/landrace_dta_gwas/published_comparison/overlap_summary.csv')
         if r['threshold']=='predicted_primary'}
rows=[dict(model=m,nam_snps=nam[m]['primary_hits'],landrace_snps=land[m]['primary_hits'],
           published_ids=matches[m]['matched_published_ids']) for m in land]
save('new_target_dta_gwas',rows,['model','nam_snps','landrace_snps','published_ids'])
rows=read('docs/results/landrace_dta_gwas/published_comparison/primary_matched_genes.csv')
cols=list(rows[0])
with (out/'landrace_dta_published_genes.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=cols,lineterminator='\n');w.writeheader();w.writerows(rows)
labels={'elastic_net':'EN','lasso':'LASSO','random_forest':'RF','xgboost':'XGB'}
def stack(x):
 parts=x.split(';')
 return r'\shortstack[l]{'+r'\\'.join(esc(p) for p in parts)+'}' if len(parts)>1 else esc(x)
with (out/'landrace_dta_published_genes.tex').open('w') as f:
 for r in rows:
  cells=[r['published_gene_id'],r['gene_ids_v4'],r['gene_ids_v5'],
         ';'.join(labels[m] for m in r['models'].split(';')),r['closest_distance_bp']]
  f.write(' & '.join(stack(c) for c in cells)+r' \\'+'\n')

# Update numerical blocks in the single-file article, preserving the prose.
import re
article=root/'manuscript/predictotype.tex'
text=article.read_text()
for table in ['within_panel_compact','maize_transfer','additional_maize_best','additional_maize_gwas','resources',
              'nam_dta_transfer','new_target_dta_gwas','landrace_dta_published_genes']:
 start='% BEGIN GENERATED '+table
 end='% END GENERATED '+table
 body=(out/(table+'.tex')).read_text().strip()
 pattern=re.escape(start)+r'.*?'+re.escape(end)
 text,count=re.subn(pattern,lambda m:start+'\n'+body+'\n'+end,text,flags=re.S)
 if count!=1:raise ValueError('Expected one generated table block: '+table)
article.write_text(text)
