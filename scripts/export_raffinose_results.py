"""Verify and archive saved raffinose results; no fitting or GWAS."""
import argparse,csv,gzip,json,math,shutil,statistics,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-raffinose-32c-ld'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--model-dir',type=Path,default=BASE/'atpoly-raffinose-32c-genomewide-ld-external-models-15498ef25426')
    ap.add_argument('--gwas-name',default='raffinose-32c-predicted-score-gwas-15498716c8873')
    a=ap.parse_args();model=a.model_dir;gwas=model/a.gwas_name
    out=ROOT/'docs/results/raffinose_32c';out.mkdir(parents=True,exist_ok=True)
    files=[]
    def copy(src,dst):
        shutil.copy2(src,dst);files.append(dict(path=str(src.resolve()),sha256=sha(src),archive=str(dst.relative_to(ROOT))))
    scores=read(model/'summary.csv');pred=read(model/'target_predictions.csv')
    assert len(scores)==10 and all(r['status']=='ok' for r in scores)
    for r in scores:
        p=[x for x in pred if x['model']==r['model']];known=[x for x in p if x['observed']!='NA']
        assert len(p)==194 and len({x['sample'] for x in p})==194 and len(known)==43
        y=[float(x['observed']) for x in known];v=[float(x['predicted']) for x in known]
        dif=[b-a for a,b in zip(y,v)]
        metrics=dict(rmse=math.sqrt(statistics.mean(x*x for x in dif)),mae=statistics.mean(abs(x) for x in dif),bias=statistics.mean(dif))
        if statistics.pstdev(v)>1e-12:metrics['correlation']=statistics.correlation(y,v)
        else:assert r['correlation']=='NA'
        for k,val in metrics.items():assert math.isclose(val,float(r[k]),rel_tol=1e-9,abs_tol=1e-9),(r['model'],k)
    for name in ['summary.csv','target_predictions.csv','measured_target_predictions.csv','unmeasured_target_predictions.csv']:
        copy(model/name,out/('prediction_summary.csv' if name=='summary.csv' else name))
    report=read(gwas/'summary.csv');design=json.loads((gwas/'design.json').read_text())
    assert design['trait']=='RAFFINOSE_32C' and set(design['models'])=={'rrblup','random_forest','xgboost','svm','dnn','rnn'}
    assert len(report)==6 and all(r['status']=='ok' and int(r['n_snps'])==79919 for r in report)
    fields=['model','marker','chromosome','position','p_value'];strict=set()
    with gzip.open(out/'score_associations.csv.gz','wt',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for metric in report:
            src=gwas/(metric['model']+'_associations.csv');rows=read(src)
            files.append(dict(path=str(src.resolve()),sha256=sha(src)))
            assert len(rows)==int(metric['n_snps'])
            hits=0
            for r in rows:
                p=float(r['p_value']);assert math.isfinite(p) and 0<=p<=1
                adjusted=min(1,p*79919*6)
                assert math.isclose(adjusted,float(r['p_bonferroni_all_models']),rel_tol=1e-9,abs_tol=1e-15)
                if adjusted<.05:hits+=1;strict.add(r['marker'])
                w.writerow(dict(model=metric['model'],**{k:r[k] for k in fields[1:]}))
            assert hits==int(metric['bonferroni_all_models_hits'])
    assert len(strict)==101
    copy(gwas/'summary.csv',out/'gwas_summary.csv');copy(gwas/'design.json',out/'gwas_design.json')
    ann=out/'gene_annotation';ann.mkdir(exist_ok=True)
    manifest=json.loads((gwas/'gene_annotation/provenance.json').read_text())
    for r in manifest['files']:assert sha(Path(r['path']))==r['sha256']
    for src in sorted((gwas/'gene_annotation').iterdir()):
        if src.suffix in ('.csv','.json','.md'):copy(src,ann/src.name)
    selected=[r for r in read(ann/'all_models_significant_snp_genes.csv') if r['gene_id'] in {'AT4G36990','AT4G14830','AT1G56410'}]
    with (out/'literature_candidate_support.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(selected[0]),lineterminator="\n");w.writeheader();w.writerows(selected)
    copy(ROOT/'docs/results/cl_score_review/chromosomes.csv',out/'chromosomes.csv')
    (out/'provenance.json').write_text(json.dumps(dict(files=files,distinct_strict_snps=len(strict),verification='Metrics recomputed from measured target predictions; six-model Bonferroni and hit counts verified.'),indent=2)+'\n')
    print('Verified and archived 10 prediction rows, 1940 predictions and 479514 association rows.')
if __name__=='__main__':main()
