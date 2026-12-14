"""Summarize the saved primary published-gene matches without new testing."""
import csv
from collections import defaultdict
from pathlib import Path
root=Path('docs/results/landrace_dta_gwas')
groups=defaultdict(list)
with (root/'published_comparison/predicted_primary_published_matches.csv').open() as f:
 for r in csv.DictReader(f):groups[r['published_legacy_gene_id']].append(r)
out=[]
for gene,z in sorted(groups.items()):
 out.append(dict(published_gene_id=gene,gene_ids_v4=';'.join(sorted({r['gene_id'] for r in z})),
  gene_ids_v5=';'.join(sorted({v for r in z for v in r['gene_id_v5'].split(';') if v})),
  models=';'.join(sorted({r['model'] for r in z})),
  closest_distance_bp=min(int(r['distance_bp']) for r in z),
  min_p=min(float(r['p_value']) for r in z),
  published_mapping_ambiguous=any(r['published_mapping_ambiguous']=='True' for r in z)))
assert len(out)==5
with (root/'published_comparison/primary_matched_genes.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out)
