"""Descriptive gene overlap against frozen published flowering-associated IDs."""
import argparse,csv,json,hashlib
from pathlib import Path
from collections import defaultdict
from bisect import bisect_left
import annotate_maize_regional_gwas as engine
def read(p):
 with Path(p).open() as f:return list(csv.DictReader(f))
def fields(v):return set(filter(None,v.split(';')))
def save(p,records,columns):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=columns,lineterminator='\n');w.writeheader();w.writerows(records)
def main(a):
 out=a.gwas/'published_comparison';out.mkdir(exist_ok=True)
 ref=read(a.reference)
 by4=defaultdict(set);by5=defaultdict(set);lookup={r['legacy_gene_id']:r for r in ref}
 for r in ref:
  for x in fields(r['gene_ids_v4']):by4[x].add(r['legacy_gene_id'])
  for x in fields(r['gene_ids_v5']):by5[x].add(r['legacy_gene_id'])
 cross={}
 for line in a.mapping.read_text().splitlines():
  s=line.split('\t')
  assert len(s)==2
  cross[s[0]]=set(filter(None,s[1].split(',')))
 maps=read(a.gwas/'scan_markers.csv')
 positions=defaultdict(list)
 for r in maps:positions[r['chromosome']].append(int(r['position']))
 for x in positions:positions[x].sort()
 genes,_=engine.genes(a.gff)
 covered4=set()
 for chrom,group in genes.items():
  sites=positions[chrom]
  for g in group:
   i=bisect_left(sites,g['gene_start']-25000)
   if i<len(sites) and sites[i]<=g['gene_end']+25000:covered4.add(g['gene_id'])
 covered5=set().union(*(cross.get(x,set()) for x in covered4))
 coverage=[]
 for r in ref:
  mapped=bool(fields(r['gene_ids_v4'])|fields(r['gene_ids_v5']))
  eligible=bool(fields(r['gene_ids_v4'])&covered4 or fields(r['gene_ids_v5'])&covered5)
  coverage.append(dict(**r,mapping_available=mapped,marker_within_25kb_of_mapped_gene=eligible))
 save(out/'reference_marker_coverage.csv',coverage,list(coverage[0]))
 reports=[];models=[r['model'] for r in read(a.gwas/'summary.csv')]
 for setname in ('predicted_primary','within_scan_bonferroni','within_scan_fdr'):
  source=a.gwas/'v5'/f'{setname}_snp_genes_with_v5.csv'
  table=read(source);expanded=[]
  for r in table:
   matches4=by4.get(r['gene_id'],set())
   matches5=set().union(*(by5.get(x,set()) for x in fields(r['gene_id_v5'])))
   for gid in sorted(matches4|matches5):
    refrow=lookup[gid]
    expanded.append(dict(**r,published_legacy_gene_id=gid,published_tables=refrow['tables'],
     match_basis='v4_and_v5' if gid in matches4&matches5 else 'v4' if gid in matches4 else 'v5',
     published_mapping_ambiguous=int(refrow['v4_match_count'])>1 or int(refrow['v5_match_count'])>1,
     direct_gene_overlap=r['relation']=='overlap'))
  cols=list(table[0]) if table else ['model','marker','gene_id','gene_id_v5','relation']
  cols+=['published_legacy_gene_id','published_tables','match_basis','published_mapping_ambiguous','direct_gene_overlap']
  save(out/(setname+'_published_matches.csv'),expanded,cols)
  for m in models:
   t=[r for r in table if r['model']==m and r['gene_id']]
   z=[r for r in expanded if r['model']==m]
   reports.append(dict(threshold=setname,model=m,candidate_genes=len({r['gene_id'] for r in t}),
    matched_candidate_genes=len({r['gene_id'] for r in z}),
    matched_published_ids=len({r['published_legacy_gene_id'] for r in z}),
    direct_overlap_published_ids=len({r['published_legacy_gene_id'] for r in z if r['direct_gene_overlap']}),
    matching_snps=len({r['marker'] for r in z}),
    testable_published_ids=sum(r['marker_within_25kb_of_mapped_gene'] for r in coverage)))
 save(out/'overlap_summary.csv',reports,list(reports[0]))
 meta=dict(published_unique_ids=len(ref),mapped_ids=sum(r['mapping_available'] for r in coverage),
   reference_ids_with_marker_coverage=sum(r['marker_within_25kb_of_mapped_gene'] for r in coverage),
   candidate_window_bp=25000,reference_sha256=engine.sha(a.reference),
   gff_sha256=engine.sha(a.gff),mapping_sha256=engine.sha(a.mapping),
   note='Descriptive overlap only. No enrichment p-value or individual phenotype accuracy is computed. Gene aliases and one-to-many cross-references are retained. Published coordinates are not used as v4 coordinates.')
 (out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
 (out/'README.md').write_text(
 '# Comparison with published Romero Navarro gene candidates\n\n'
 'Primary significance is Bonferroni across nine predicted scans and retained markers. '
 'Within-scan Bonferroni and BH-FDR sets are reported separately. '
 'Matches are by v4 or v5 gene-ID cross-reference. Direct gene overlap and nearby '
 'candidates within 25 kb are distinguished. A match is not an independently '
 'validated causal association. No measured landrace FT data are used. '
 'Unmapped and uncovered reference IDs remain flagged in the coverage table. '
 'The published study used its original testcross design and environments. '
 'No chance-adjusted enrichment or retraining permutation test is performed here.\n')
 print(json.dumps(meta,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--gwas',type=Path,default=Path('landrace-dta-gwas-v1'))
 p.add_argument('--reference',type=Path,default=Path('docs/results/romero_navarro_reference/published_genes_with_v4_v5.csv'))
 p.add_argument('--gff',type=Path,default=Path('../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz'))
 p.add_argument('--mapping',type=Path,default=Path('../annotation/B73v4_to_B73v5.tsv'))
 main(p.parse_args())
