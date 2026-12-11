"""Archive measured traits, predictions, score scans and candidates for three-trait figures.
Reads completed results only: no prediction fitting, imputation or GWAS.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics
from export_ft10_transfer_results import read, write, check, close, MODELS

ROOT = Path(__file__).resolve().parents[1]
TRAITS = {'d13c': ('D13C', 'd13c'), 'stomatal_density': ('STOMATAL_DENSITY', 'stomatal-density'),
          'stomatal_size': ('STOMATAL_SIZE', 'stomatal-size')}
# Illustrative, literature-reviewed candidates; not an exhaustive discovery set.
CANDIDATES = {
 'AT1G62580': ('NOGC1','Guard-cell closure','https://pmc.ncbi.nlm.nih.gov/articles/PMC3608778/'),
 'AT4G24415': ('MIR824','Stomatal development','https://pmc.ncbi.nlm.nih.gov/articles/PMC2002609/'),
 'AT5G15310': ('MYB16','Stomatal development/density','https://pmc.ncbi.nlm.nih.gov/articles/PMC8774054/'),
 'AT5G63110': ('HDA6','Stomatal development/density','https://pmc.ncbi.nlm.nih.gov/articles/PMC13594222/'),
 'AT1G69770': ('CMT3','Stomatal and epidermal cell density','https://pmc.ncbi.nlm.nih.gov/articles/PMC3733579/'),
 'AT3G51860': ('CAX3','Guard-cell physiology','https://pmc.ncbi.nlm.nih.gov/articles/PMC3490596/'),
 'AT3G51850': ('CPK13','Guard-cell opening','https://pmc.ncbi.nlm.nih.gov/articles/PMC4149717/')}

def ranks(values):
    order=sorted(range(len(values)),key=values.__getitem__);out=[0.0]*len(values)
    i=0
    while i<len(order):
        j=i+1
        while j<len(order) and values[order[j]]==values[order[i]]:j+=1
        for k in order[i:j]:out[k]=(i+1+j)/2
        i=j
    return out

def summarize_candidates(candidates):
    result=[]
    for gid in CANDIDATES:
        x=[r for r in candidates if r['gene_id']==gid]
        if not x:continue
        row=dict(gene_id=gid,gene_name=x[0]['gene_name'],
            snp=';'.join(sorted({r['chromosome']+':'+r['position'] for r in x})),
            distance_bp=';'.join(sorted({r['distance_bp'] for r in x})))
        for trait in TRAITS:
            row[trait]=';'.join(sorted({r['model'] for r in x if r['trait']==trait}))
        row.update(evidence_category=x[0]['evidence_category'],reference_url=x[0]['reference_url'])
        result.append(row)
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root',type=Path,default=Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data')
    args=parser.parse_args();out=ROOT/'docs/results/stomatal_transfer';out.mkdir(parents=True,exist_ok=True)
    provenance=[];phenotypes={};summaries=[];predictions=[];scans=[];candidates=[];target_ids=None
    def record(path):
        path=Path(path);h=hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
        provenance.append(dict(path=str(path),sha256=h.hexdigest()))
        return h.hexdigest()
    for trait,(column,slug) in TRAITS.items():
        cp=args.data_root/(slug+'-phenotype-audit')/(column+'_cohort.json');record(cp)
        cohort=json.loads(cp.read_text())
        ids=set(cohort['target_ids'])
        check(len(ids)==194 and not ids & set(cohort['train_ids']),'Overlapping source/target')
        if target_ids is not None:check(ids==target_ids,'Target panels differ')
        target_ids=ids
        for role,key,idcol,expected in [('source','source_phenotypes','IID',cohort['train_ids']),
                                      ('target','target_phenotypes','sample',cohort['evaluation_ids'])]:
            path=Path(cohort[key]);check(record(path)==cohort[role+'_sha256'],'Phenotype hash differs')
            values=read(path);check(len(values)==len(expected) and {r[idcol] for r in values}==set(expected),'Cohort mismatch')
            for r in values:
                value=float(r[column]);check(math.isfinite(value),'Nonfinite observation')
                phenotypes.setdefault((role,r[idcol]),{})[trait]=value
        annotation=ROOT/'docs/results'/f'{trait}_score_annotation'
        manifest=annotation/'provenance.json';record(manifest)
        gwas=Path(json.loads(manifest.read_text())['gwas_dir']);run=gwas.parent
        summary=read(run/'summary.csv');pred=read(run/'target_predictions.csv')
        record(run/'summary.csv');record(run/'target_predictions.csv')
        check(len(summary)==10 and {r['model'] for r in summary}==MODELS,'Incomplete models')
        for row in summary:
            model=row['model'];pr=[r for r in pred if r['model']==model]
            check(row['status']=='ok' and len(pr)==194 and {r['sample'] for r in pr}==ids,'Incomplete prediction run')
            y=[];yp=[]
            for r in pr:
                check(math.isfinite(float(r['predicted'])),'Invalid prediction')
                known=phenotypes.get(('target',r['sample']),{}).get(trait)
                if known is None:check(r['observed']=='NA','Unmeasured outcome overwritten')
                else:
                    close(r['observed'],known,'Observed values changed');y.append(known);yp.append(float(r['predicted']))
            check(len(y)==int(row['n']),'Scored sample count differs')
            errors=[b-a for a,b in zip(y,yp)]
            for metric,v in dict(rmse=math.sqrt(statistics.mean(e*e for e in errors)),mae=statistics.mean(abs(e) for e in errors),bias=statistics.mean(errors)).items():close(row[metric],v,'Metric differs')
            if model!='source_mean':close(row['correlation'],statistics.correlation(y,yp),'Prediction correlation differs')
            else:check(row['correlation']=='NA' and len(set(yp))==1,'Invalid baseline')
            family='Baseline' if model=='source_mean' else 'DL' if model in {'dnn','cnn','rnn'} else 'ML'
            summaries.append(dict(trait=trait,family=family,**row))
        predictions.extend(dict(trait=trait,**r) for r in pred)
        report=read(gwas/'summary.csv');record(gwas/'summary.csv')
        check(len(report)==9 and {r['model'] for r in report}==MODELS-{'source_mean'},'Incomplete GWAS models')
        # Full scan data, not significant-only or thinned: compact gzip for reproducible figures.
        fields=['model','marker','chromosome','position','p_value']
        with gzip.open(out/f'{trait}_associations.csv.gz','wt',newline='') as dest:
            w=csv.DictWriter(dest,fieldnames=fields,lineterminator='\n');w.writeheader()
            for r in report:
                check(r['status']=='ok','Failed scan');path=gwas/(r['model']+'_associations.csv');record(path)
                rows=read(path);check(len(rows)==int(r['n_snps']),'Wrong scan length')
                n_strict=n_model=0;family_size=int(r['n_snps'])*len(report)
                for x in rows:
                    p=float(x['p_value']);check(math.isfinite(p) and 0<=p<=1,'Invalid p value')
                    close(x['p_bonferroni_all_models'],min(1,p*family_size),'Wrong multiplicity')
                    n_strict+=float(x['p_bonferroni_all_models'])<.05
                    n_model+=float(x['p_bonferroni_model'])<.05
                    w.writerow(dict(model=r['model'],**{k:x[k] for k in fields if k!='model'}))
                check((n_strict,n_model)==(int(r['bonferroni_all_models_hits']),int(r['bonferroni_model_hits'])),'Hit-count mismatch')
                scans.append(dict(trait=trait,**{k:v for k,v in r.items() if k!='associations_csv'}))
        path=annotation/'all_models_significant_snp_genes.csv';record(path)
        for r in read(path):
            if r['gene_id'] in CANDIDATES and r['within_window']=='True':
                name,evidence,url=CANDIDATES[r['gene_id']]
                candidates.append(dict(trait=trait,gene_id=r['gene_id'],gene_name=name,model=r['model'],
                    chromosome=r['chromosome'],position=r['position'],distance_bp=r['distance_to_gene_bp'],
                    relation=r['gene_relation'],p_value=r['p_value'],p_bonferroni_all_models=r['p_bonferroni_all_models'],
                    evidence_category=evidence,reference_url=url))
    # Include every predicted target, keeping missing phenotypes explicit.
    for sid in target_ids:phenotypes.setdefault(('target',sid),{})
    measured=[];correlations=[]
    for (role,sid),values in sorted(phenotypes.items()):
        measured.append(dict(role=role,sample=sid,complete_case=len(values)==3,**{t:values.get(t,'NA') for t in TRAITS}))
    for role in ['source','target']:
        complete=[r for r in measured if r['role']==role and r['complete_case']]
        for x,y in [('stomatal_size','stomatal_density'),('stomatal_size','d13c'),('stomatal_density','d13c')]:
            xv=[r[x] for r in complete];yv=[r[y] for r in complete]
            correlations.append(dict(cohort=role,x=x,y=y,n=len(complete),pearson_r=statistics.correlation(xv,yv),
                                     spearman_rho=statistics.correlation(ranks(xv),ranks(yv)),selection='all_three_measured'))
    write(out/'measured_phenotypes.csv',measured);write(out/'measured_correlations.csv',correlations)
    write(out/'prediction_summary.csv',summaries);write(out/'target_predictions.csv',predictions)
    write(out/'gwas_summary.csv',scans);write(out/'candidate_gene_support.csv',candidates)
    write(out/'candidate_gene_summary.csv',summarize_candidates(candidates))
    gff=Path(json.loads(manifest.read_text())['gff']);record(gff)
    chromosomes=[]
    with gff.open() as f:
        for line in f:
            if line.startswith('##sequence-region '):
                _,chrom,start,end=line.split()
                if chrom in {'1','2','3','4','5'}:
                    chromosomes.append(dict(chromosome=chrom,length_bp=int(end)))
            elif not line.startswith('#'):break
    check(len(chromosomes)==5,'Missing TAIR10 chromosome bounds')
    write(out/'chromosomes.csv',sorted(chromosomes,key=lambda r:r['chromosome']))
    write(out/'input_provenance.csv',provenance)
    print('Verified/exported measured phenotypes, 30 prediction scores, 27 full scans and candidate support. No fitting.')
    for row in correlations:print(row)

if __name__=='__main__':main()
