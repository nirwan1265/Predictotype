"""Check every displayed threshold/count against archived scan summaries."""
import csv,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
def rows(p):
 with p.open() as f:return list(csv.DictReader(f))
manifest=json.loads((ROOT/'manuscript/data/figures/manifest.json').read_text())
for rel,digest in manifest['sources_sha256'].items():
 assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==digest,rel
for cfg in manifest['gwas']:
 report=rows(ROOT/cfg['summary'])
 if cfg['trait']:report=[r for r in report if r['trait']==cfg['trait']]
 if cfg.get('crop')=='sorghum':report=[r for r in report if r['condition']=='LIN' and r['outcome']=='sum_PC']
 actual=rows(ROOT/('manuscript/data/figures/'+cfg['name']+'_counts.csv'))
 for r in actual:
  assert abs(float(r['bonferroni_raw_p'])-.05/cfg['tests'])<1e-20
  if cfg['paired']:
   expected=int(report[0][r['model']+'_bonferroni_hits'])
  else:
   row=next(x for x in report if x['model']==r['model'])
   key='batch_primary_hits' if cfg.get('crop')=='sorghum' else ('primary_hits' if cfg['wide'] or cfg.get('crop')=='maize' else 'bonferroni_all_models_hits')
   expected=int(row[key])
  assert int(r['significant_points'])==expected,(cfg['name'],r['model'],expected,r['significant_points'])
for name in [r['name'] for r in manifest['correlations']+manifest['gwas']]+['stomatal_measured_correlations']:
 for ext in ('png','pdf'):assert (ROOT/'manuscript/results/figures'/(name+'.'+ext)).stat().st_size>1000
print('All source hashes, original thresholds, significant-point counts and figure outputs agree.')
