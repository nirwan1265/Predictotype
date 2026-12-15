"""Review existing class-sum scans and a pathway-defined lipid ratio subset.

No models or GWAS are rerun. Original 2,754-scan correction is retained.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
from urllib.parse import unquote

ROOT=Path(__file__).resolve().parents[1]
LPCAT='https://pmc.ncbi.nlm.nih.gov/articles/PMC3873549/'
LPEAT='https://pmc.ncbi.nlm.nih.gov/articles/PMC2690597/'
SYNTHESIS='https://pmc.ncbi.nlm.nih.gov/articles/PMC10135979/'
PATHWAYS='https://pmc.ncbi.nlm.nih.gov/articles/PMC3563272/'
REMODELING='https://onlinelibrary.wiley.com/doi/full/10.1111/tpj.15273'
PSD='https://pubmed.ncbi.nlm.nih.gov/12857846/'

# Biological selection is defined here, not by p-value ranking. Values are pool
# balances; none estimates metabolic flux or a conversion rate.
RATIOS=[
 ('PC','LPC','direct_reaction','PC acyl editing / LPC reacylation','LPCAT; phospholipase A',LPCAT),
 ('PE','LPE','direct_reaction','LPE reacylation to PE','LPEAT',LPEAT),
 ('PA','DG','direct_reaction','PA dephosphorylation and DG phosphorylation','PAP/LPP; DGK',PATHWAYS),
 ('DG','TG','direct_reaction','DG acylation to storage TG','DGAT; PDAT',SYNTHESIS),
 ('MGDG','DGDG','direct_reaction','Addition of a second galactose to MGDG','DGD1/DGD2',PATHWAYS),
 ('PS','PE','direct_reaction','PS decarboxylation to PE','PSD',PSD),
 ('PC','PA','direct_reaction','PC hydrolysis to PA','PLD',SYNTHESIS),
 ('PC','DG','pathway_exchange','DG/PC synthesis and exchange','CPT/AAPT; NPC; PDCT',SYNTHESIS),
 ('PC','PE','membrane_balance','Major membrane phospholipid balance; not assumed direct PC-to-PE conversion','Kennedy pathways; PEAMT/PECT context',PATHWAYS),
 ('DGDG','PC','remodeling_balance','Galactolipid versus phospholipid balance during P remodeling','DGD; phospholipid turnover',REMODELING),
 ('DGDG','PE','remodeling_balance','Galactolipid versus phospholipid balance during P remodeling','DGD; phospholipid turnover',REMODELING),
 ('SQDG','PG','remodeling_balance','Sulfolipid versus phospholipid balance in plastid membranes','SQD; PG synthesis/turnover',PATHWAYS),
]


def rows(path):
    with Path(path).open() as f:return list(csv.DictReader(f))


def table(path,data,fields=None):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def catalog():
    result=[]
    for a,b,kind,why,enzymes,source in RATIOS:
        first,second=sorted((a,b))
        result.append(dict(display_ratio=a+'/'+b,numerator=a,denominator=b,
            original_outcome='ratio_'+first+'__'+second,display_effect_sign=1 if first==a else -1,
            relationship=kind,rationale=why,enzymes_or_pathway_context=enzymes,reference=source,
            interpretation='Predicted class-intensity pool balance, not flux or enzyme activity'))
    if len({r['original_outcome'] for r in result})!=len(result):raise ValueError('Reverse duplicate ratio')
    return result


def component_flags(scans):
    """A varying ratio can inherit its signal from one nonconstant component."""
    sums={(r['condition'],r['model'],r['numerator']):r for r in scans if r['kind']=='sum'}
    requested={r['original_outcome']:r for r in catalog()}
    for r in scans:
        if r['kind']!='ratio':continue
        spec=requested[r['outcome']]
        a=sums[(r['condition'],r['model'],spec['numerator'])]
        b=sums[(r['condition'],r['model'],spec['denominator'])]
        r.update(numerator_sum_status=a['status'],denominator_sum_status=b['status'],
            numerator_sum_sd=a['sd_input'],denominator_sum_sd=b['sd_input'],
            both_components_variable=a['status']=='ok' and b['status']=='ok')


def export(a):
    """On HPC, read only existing primary hit files plus small summaries."""
    root=a.root;out=a.output
    if out.exists():raise FileExistsError('Preserve existing review export')
    status=json.loads((root/'gwas_status.json').read_text())
    if not status['complete'] or status['missing_batches']:raise ValueError('GWAS report incomplete')
    summary=rows(root/'gwas_summary.csv');design=json.loads((root/'design.json').read_text())
    if len(summary)!=2754 or design['requested_scans']!=2754:raise ValueError('Unexpected original scan universe')
    selected={r['original_outcome']:r for r in catalog()};lookups={}
    for t in rows(root/'tasks.csv'):
        folder=root/'batches'/t['task']
        done=json.loads((folder/'complete.json').read_text())
        if done['manifest_md5']!=hashlib.md5((root/'manifest.json').read_bytes()).hexdigest():raise ValueError('Stale batch signature')
        if done['summary_md5']!=hashlib.md5((folder/'scan_summary.csv').read_bytes()).hexdigest():raise ValueError('Changed batch summary')
        if done['inventory_md5']!=hashlib.md5((folder/'output_inventory.csv').read_bytes()).hexdigest():raise ValueError('Changed batch inventory')
        for r in rows(folder/'scan_summary.csv'):lookups[(r['condition'],r['model'],r['outcome'])]=folder
    out.mkdir();retained=[];hits=[];inventory=[]
    for r in summary:
        if r['kind']!='sum' and r['outcome'] not in selected:continue
        requested=selected.get(r['outcome']);display=requested['display_ratio'] if requested else r['numerator']
        sign=requested['display_effect_sign'] if requested else 1
        retained.append(dict(r,display_outcome=display,display_effect_sign=sign,
            min_p_underflow=r['status']=='ok' and float(r['min_p'])==0,
            null_delta_at_lower_bound=r['status']=='ok' and float(r['delta'])<=1.01e-9))
        if r['status']!='ok':continue
        folder=lookups[(r['condition'],r['model'],r['outcome'])]
        path=folder/r['outcome']/'batch_primary_hits.tsv.gz'
        item=next(x for x in rows(folder/'output_inventory.csv') if x['file']==str(path.relative_to(folder)))
        if path.stat().st_size!=int(item['bytes']) or hashlib.md5(path.read_bytes()).hexdigest()!=item['md5']:
            raise ValueError('Changed primary hit output')
        with gzip.open(path,'rt') as f:data=list(csv.DictReader(f,delimiter='\t'))
        if len(data)!=int(r['batch_primary_hits']):raise ValueError('Primary hit count differs')
        for hit in data:
            if float(hit['p_bonferroni_batch'])>=.05:raise ValueError('Not an original primary hit')
            hits.append(dict(condition=r['condition'],model=r['model'],outcome=r['outcome'],kind=r['kind'],
                display_outcome=display,display_effect_sign=sign,**hit,beta_as_requested=float(hit['beta'])*sign))
        inventory.append(dict(condition=r['condition'],model=r['model'],outcome=r['outcome'],file=str(path),md5=item['md5'],rows=len(data)))
    table(out/'selected_scan_summary.csv',retained);table(out/'biological_ratios.csv',catalog());table(out/'source_hit_inventory.csv',inventory)
    with gzip.open(out/'selected_primary_hits.tsv.gz','wt') as f:
        w=csv.DictWriter(f,fieldnames=list(hits[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(hits)
    for name in ('gwas_status.json','design.json'):(out/name).write_bytes((root/name).read_bytes())
    result=dict(complete=True,selected_scans=len(retained),primary_marker_scan_associations=len(hits),
        ratio_subset='Pathway-based review after full-screen completion, not a preregistered confirmatory subset',
        significance='Original Bonferroni over 217316 markers * 2754 planned scans retained unchanged',
        checks='Batch signatures, summary/inventory hashes, selected primary-file MD5s and row counts verified',
        source_summary_sha256=sha(root/'gwas_summary.csv'),source_manifest_sha256=sha(root/'manifest.json'))
    result['outputs']={p.name:sha(p) for p in out.iterdir() if p.is_file()}
    (out/'export_complete.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


def canonical(c):
    c=c.removeprefix('Chr').removeprefix('chr')
    return str(int(c)) if c.isdigit() else c


def gene_index(gff,window):
    index=defaultdict(list);header=[]
    with gzip.open(gff,'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):break
            if line.startswith('#'):
                if line.strip()!='###':header.append(line.strip())
                continue
            r=line.rstrip().split('\t')
            if len(r)!=9 or r[2]!='gene':continue
            attr={k:unquote(v) for k,v in (s.split('=',1) for s in r[8].split(';') if '=' in s)}
            gene=dict(gene_id=attr.get('gene_id',attr.get('ID','').removeprefix('gene:')),chromosome=canonical(r[0]),
                gene_start=int(r[3]),gene_end=int(r[4]),strand=r[6],description=attr.get('description',''))
            for b in range(max(1,gene['gene_start']-window)//100000,(gene['gene_end']+window)//100000+1):
                index[(gene['chromosome'],b)].append(gene)
    if not any('genome-build' in s and 'Sorghum_bicolor_NCBIv3' in s for s in header):raise ValueError('GFF3 does not identify matching NCBIv3 assembly')
    return index,header


def review(a):
    source=a.root;out=a.output
    if out.exists():raise FileExistsError('Preserve existing review tables')
    done=json.loads((source/'export_complete.json').read_text())
    for rel,digest in done['outputs'].items():
        if sha(source/rel)!=digest:raise ValueError('Review export changed')
    scans=rows(source/'selected_scan_summary.csv');component_flags(scans)
    byscan={(r['condition'],r['model'],r['outcome']):r for r in scans}
    index,header=gene_index(a.gff,a.window);out.mkdir(parents=True)
    table(out/'biological_ratios.csv',catalog())
    table(out/'sum_scan_summary.csv',[r for r in scans if r['kind']=='sum'])
    table(out/'ratio_scan_summary.csv',[r for r in scans if r['kind']=='ratio'])
    def reduce(kind):
        result=[]
        for display in sorted({r['display_outcome'] for r in scans if r['kind']==kind}):
            entry=dict(outcome=display)
            for c in ('CTL','LIN'):
                rr=[r for r in scans if r['kind']==kind and r['display_outcome']==display and r['condition']==c]
                good=[r for r in rr if int(r['batch_primary_hits'])>0]
                entry.update({c+'_successful_scans':sum(r['status']=='ok' for r in rr),c+'_skipped_scans':sum(r['status']!='ok' for r in rr),
                    c+'_models_with_primary_hits':len(good),c+'_primary_marker_scan_associations':sum(int(r['batch_primary_hits']) for r in rr),
                    c+'_models':';'.join(r['model'] for r in good)})
                if kind=='ratio':
                    both=[r for r in good if r['both_components_variable']]
                    entry.update({c+'_primary_models_both_components_variable':len(both),
                        c+'_both_variable_models':';'.join(r['model'] for r in both),
                        c+'_scans_with_constant_component':sum(not r['both_components_variable'] for r in rr)})
            result.append(entry)
        return result
    table(out/'sum_overview.csv',reduce('sum'));table(out/'ratio_overview.csv',reduce('ratio'))
    by_marker={};genes={};leadrows=[];snps=defaultdict(set);conditions=defaultdict(set)
    with gzip.open(source/'selected_primary_hits.tsv.gz','rt') as f:
        for hit in csv.DictReader(f,delimiter='\t'):
            marker=hit['marker'] if 'marker' in hit else hit['markers']
            if marker not in by_marker:
                c,pos,*_=marker.split(':');c=canonical(c);pos=int(pos)
                by_marker[marker]=[(g,max(g['gene_start']-pos,pos-g['gene_end'],0)) for g in index[(c,pos//100000)]
                    if max(g['gene_start']-pos,pos-g['gene_end'],0)<=a.window]
            snps[(hit['kind'],hit['condition'],hit['display_outcome'])].add(marker)
            for g,distance in by_marker[marker]:
                key=(hit['kind'],hit['condition'],hit['display_outcome'],g['gene_id'])
                entry=genes.setdefault(key,dict(kind=hit['kind'],condition=hit['condition'],outcome=hit['display_outcome'],**g,
                    models=set(),markers=set(),models_both_variable=set(),min_p_value=1.,min_distance_bp=a.window))
                entry['models'].add(hit['model']);entry['markers'].add(marker)
                if hit['kind']=='ratio' and byscan[(hit['condition'],hit['model'],hit['outcome'])]['both_components_variable']:
                    entry['models_both_variable'].add(hit['model'])
                entry['min_p_value']=min(entry['min_p_value'],float(hit['p_value']));entry['min_distance_bp']=min(entry['min_distance_bp'],distance)
                conditions[(hit['kind'],hit['display_outcome'],g['gene_id'])].add(hit['condition'])
    for kind in ('sum','ratio'):
        result=[]
        for entry in genes.values():
            if entry['kind']!=kind:continue
            key=(kind,entry['outcome'],entry['gene_id'])
            row=dict(entry,n_models=len(entry['models']),n_unique_markers=len(entry['markers']),
                models=';'.join(sorted(entry['models'])),markers=';'.join(sorted(entry['markers'])),
                models_both_variable=';'.join(sorted(entry['models_both_variable'])),
                shared_CTL_LIN=len(conditions[key])==2,annotation='Positional candidate within '+str(a.window)+' bp; no functional validation')
            if kind=='ratio':row['n_models_both_variable']=len(entry['models_both_variable'])
            else:row.pop('models_both_variable')
            result.append(row)
        result.sort(key=lambda r:(r['outcome'],r['condition'],-r['n_models'],r['min_p_value'],r['gene_id']))
        table(out/(kind+'_candidate_genes.csv'),result)
        overview=rows(out/(kind+'_overview.csv'))
        for r in overview:
            for c in ('CTL','LIN'):
                r[c+'_unique_primary_markers']=len(snps[(kind,c,r['outcome'])])
                r[c+'_candidate_genes']=sum(e['outcome']==r['outcome'] and e['condition']==c for e in result)
        table(out/(kind+'_overview.csv'),overview)
    for scan in scans:
        if scan['status']!='ok' or int(scan['batch_primary_hits'])==0:continue
        marker=scan['top_marker']
        for g,distance in by_marker.get(marker,[]):
            leadrows.append(dict(kind=scan['kind'],condition=scan['condition'],model=scan['model'],outcome=scan['display_outcome'],
                marker=marker,p_value=scan['min_p'],both_components_variable=scan.get('both_components_variable','not_applicable'),**g,distance_bp=distance))
    table(out/'primary_lead_marker_genes.csv',leadrows)
    status=json.loads((source/'gwas_status.json').read_text());design=json.loads((source/'design.json').read_text())
    summary=dict(gwas_status=status,n=design['n'],markers=design['markers'],annotation_window_bp=a.window,
        selected_ratio_count=len(RATIOS),selected_scan_count=len(scans),original_primary_p_threshold=.05/design['total_planned_tests'],
        min_p_underflow_scans=sum(r['min_p_underflow']=='True' for r in scans),
        null_delta_lower_bound_scans=sum(r['null_delta_at_lower_bound']=='True' for r in scans),
        selected_ratio_scans_with_constant_component=sum(r['kind']=='ratio' and not r['both_components_variable'] for r in scans),
        ratio_primary_scans_both_variable=sum(r['kind']=='ratio' and r['both_components_variable'] and int(r['batch_primary_hits'])>0 for r in scans),
        selected_primary_unique_markers=len(by_marker),sum_primary_marker_scan_associations=sum(int(r['batch_primary_hits']) for r in scans if r['kind']=='sum'),
        ratio_primary_marker_scan_associations=sum(int(r['batch_primary_hits']) for r in scans if r['kind']=='ratio'),
        gff_sha256=sha(a.gff),gff_header=header,source_export_sha256=sha(source/'export_complete.json'),
        review_script_sha256=sha(Path(__file__)),
        interpretation='Exploratory genotype-derived lipid-score associations; gene proximity, repeated model support and class ratios do not validate function or flux')
    summary['outputs']={p.name:sha(p) for p in out.iterdir() if p.is_file()}
    (out/'review_complete.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['export','review'])
    p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--window',type=int,default=25000)
    p.add_argument('--gff',type=Path,default=Path.home()/'Documents/Research/data/GFF3/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.62.gff3.gz')
    a=p.parse_args()
    if a.window<0:p.error('Annotation window must be nonnegative')
    {'export':export,'review':review}[a.action](a)
