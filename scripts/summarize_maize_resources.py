"""Collate per-fit clocks and GNU time measurements after model completion."""
import csv
from pathlib import Path
import sys
root=Path(sys.argv[1])
models=['rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn']
rows=[]
for i,m in enumerate(models,1):
 with (root/m/'fit_runtime.csv').open() as f:r=next(csv.DictReader(f))
 path=root/'resources'/f'model-{i}.txt'
 lines=path.read_text().splitlines()
 for line in lines:
  text=line.strip()
  if text.startswith('Maximum resident set size (kbytes):'):
   r['process_peak_rss_mib']=float(text.rsplit(':',1)[1])/1024
  if text.startswith('Elapsed (wall clock) time'):
   elapsed=text.split('): ',1)[1]
   parts=list(map(float,elapsed.split(':')))
   r['process_elapsed_seconds']=sum(v*60**j for j,v in enumerate(reversed(parts)))
 rows.append(r)
with (root/'resource_summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n");w.writeheader();w.writerows(rows)
