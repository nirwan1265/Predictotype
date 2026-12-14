"""Add official legacy-to-v4/v5 gene cross-references to published gene lists."""
from pathlib import Path
import csv,json,hashlib
root=Path('docs/results/romero_navarro_reference')
def read(p):
 with p.open() as f:return list(csv.DictReader(f))
def mapping(p,prefix):
 result={}
 for line in p.read_text().splitlines():
  f=line.split('\t')
  if len(f)!=2:raise ValueError('Expected two mapping columns')
  result[f[0]]=[x for x in f[1].split(',') if x.startswith(prefix)]
 return result
p4=root/'crossrefs/B73v3_to_B73v4.tsv'
p5=root/'crossrefs/B73v3_to_B73v5.tsv'
m4=mapping(p4,'Zm00001d');m5=mapping(p5,'Zm00001eb')
sets={s:{r['ID'] for r in read(root/(s+'.csv'))} for s in ('SupplementaryTable2','SupplementaryTable3')}
out=[]
for gid in sorted(set.union(*sets.values())):
 out.append(dict(legacy_gene_id=gid,tables=';'.join(s for s in sets if gid in sets[s]),
  gene_ids_v4=';'.join(m4.get(gid,[])),gene_ids_v5=';'.join(m5.get(gid,[])),
  v4_match_count=len(m4.get(gid,[])),v5_match_count=len(m5.get(gid,[]))))
with (root/'published_genes_with_v4_v5.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out)
meta=dict(distinct_reference_ids=len(out),table2_unique=len(sets['SupplementaryTable2']),
 table3_unique=len(sets['SupplementaryTable3']),shared_ids=len(set.intersection(*sets.values())),
 mapped_v4=sum(bool(r['gene_ids_v4']) for r in out),mapped_v5=sum(bool(r['gene_ids_v5']) for r in out),
 multiple_v4=sum(r['v4_match_count']>1 for r in out),multiple_v5=sum(r['v5_match_count']>1 for r in out),
 mapping_files=[dict(file=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in (p4,p5)],
 note='Gene ID correspondence only. Source interval coordinates are not lifted to v4 or v5. Multiple mappings retained.',
 study='https://doi.org/10.1038/ng.3784',
 crossrefs='https://download.maizegdb.org/Pan-genes/B73_gene_xref/',
 interpretation='Published candidate list, not a causal truth set or individual-level phenotype measurements.')
(root/'mapping_summary.json').write_text(json.dumps(meta,indent=2)+'\n')
print(json.dumps(meta,indent=2))
