"""Run from Predictotype root after transfer_consensus("raffinose")."""
from pathlib import Path
from collections import defaultdict
import annotate_d13c_gwas as a

base = Path('raffinose-consensus-v1')
out = base/'gene_annotation'
out.mkdir(exist_ok=True)
gff = Path.home()/'Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3'
old = {r['markers']:r['models'] for r in a.read('docs/results/raffinose_32c/gene_annotation/all_models_significant_snps.csv')}
hits = sorted([r for r in a.read(base/'constrained_associations.csv') if a.significant(r['q_bh_model']) or a.significant(r['p_bonferroni_model'])],key=lambda r:float(r['p_value']))
def site(r):
    return a.chromosome(r['chromosome']),int(r['position'])
genes,ctx,header = a.parse_gff(gff,{site(r) for r in hits})
assert any('TAIR10' in s for s in header)
for r in hits:
    r['prior_six_scan_bonferroni_models']=old.get(r['marker'],'')
rows=[dict(**r,**g) for r in hits for g in a.annotate_site(*site(r),genes,ctx,10000)]
def save(name,rs):
    a.write(out/(name+'.csv'),rs,list(rs[0]))
for name,key in [('bonferroni','p_bonferroni_model'),('fdr','q_bh_model')]:
    rr=[r for r in rows if a.significant(r[key])]
    save(name+'_snp_genes',rr)
    save(name+'_nearest',[r for r in rr if r['is_nearest']])
    groups=defaultdict(list)
    for r in rr:
        if r['within_window']: groups[r['gene_id']].append(r)
    summary=[]
    for gid,group in groups.items():
        r=min(group,key=lambda x:x['distance_to_gene_bp'])
        summary.append(dict(gene_id=gid,gene_name=r['gene_name'],description=r['description'],closest_snp=r['marker'],distance_bp=r['distance_to_gene_bp'],context=r['overlapping_features'],p_closest=r['p_value'],q_closest=r['q_bh_model'],all_snps=';'.join(x['marker'] for x in group)))
    save(name+'_genes',summary)
    print(name,len({r['marker'] for r in rr}),len(groups),sum(r['distance_bp']==0 for r in summary),len({r['marker'] for r in rr if r['marker'] in old}))
