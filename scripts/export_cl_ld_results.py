"""Verify and archive the completed cauline leaf number LD prediction run only.
No training, GWAS, genotype export or imputation. Python standard library only.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import statistics
from export_ft10_transfer_results import read, write, check, close, MODELS

ROOT = Path(__file__).resolve().parents[1]
RUN = 'atpoly-cl-ld-gwas-comparison/atpoly-cl-genomewide-ld-external-models-1549837fca68a'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-root',type=Path,default=Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data')
    a=p.parse_args();source=a.data_root/RUN
    summary=read(source/'summary.csv');predictions=read(source/'target_predictions.csv')
    ph=read(source/'inputs/phenotypes.csv')
    check(len(ph)==1012 and len({r['sample'] for r in ph})==1012,'Duplicate/incomplete phenotype inputs')
    train={r['sample']:float(r['CL']) for r in ph if r['role']=='source_train'}
    target={r['sample']:r['CL'] for r in ph if r['role']=='target_test'}
    observed={s:float(v) for s,v in target.items() if v!='NA'}
    check((len(train),len(target),len(observed))==(818,194,86),'Unexpected cohort counts')
    check(not train.keys() & target.keys(),'Source/target overlap')
    check(all(math.isfinite(v) for v in [*train.values(),*observed.values()]),'Invalid observed outcomes')
    cohort=json.loads((a.data_root/'cl-phenotype-audit/CL_cohort.json').read_text())
    check(set(cohort['train_ids'])==train.keys() and set(cohort['target_ids'])==target.keys() and
          set(cohort['evaluation_ids'])==observed.keys(),'Frozen cohort differs from model inputs')
    check(len(summary)==10 and {r['model'] for r in summary}==MODELS,'Incomplete model summary')
    check(len(predictions)==1940 and {r['model'] for r in predictions}==MODELS,'Incomplete predictions')
    exported=[]
    for r in summary:
        model=r['model'];pr=[v for v in predictions if v['model']==model]
        check(len(pr)==194 and {v['sample'] for v in pr}==target.keys(),'Prediction ID mismatch')
        check(r['status']=='ok' and not r['error'],'Failed model')
        check(tuple(int(r[k]) for k in ('n_train','n_snps','n_predicted','n'))==(818,141292,194,86),'Wrong sample/marker counts')
        y=[];yp=[]
        for v in pr:
            check(math.isfinite(float(v['predicted'])),'Nonfinite prediction')
            if v['sample'] not in observed:
                check(v['observed']=='NA','Unmeasured outcome replaced by a value')
            else:
                close(v['observed'],observed[v['sample']],'Observed outcome mismatch')
                y.append(float(v['observed']));yp.append(float(v['predicted']))
        errors=[b-a for a,b in zip(y,yp)]
        for k,value in dict(rmse=math.sqrt(statistics.mean(e*e for e in errors)),
                            mae=statistics.mean(abs(e) for e in errors),bias=statistics.mean(errors)).items():
            close(r[k],value,f'{model}: {k} differs from saved predictions')
        if model=='source_mean':
            check(r['correlation']=='NA' and len({v['predicted'] for v in pr})==1,'Invalid constant baseline')
            close(yp[0],statistics.mean(train.values()),'Wrong source-mean baseline')
        else:close(r['correlation'],statistics.correlation(y,yp),'Correlation differs')
        family='Baseline' if model=='source_mean' else ('DL' if model in {'dnn','cnn','rnn'} else 'ML')
        exported.append(dict(selection='ld',family=family,**r,source_run=RUN))
    combined=read(a.data_root/'atpoly-cl-ld-gwas-comparison/model-comparison-154986a715abe/comparison.csv')
    combined=[r for r in combined if r['selection']=='ld']
    check(len(combined)==10 and {r['model'] for r in combined}==MODELS,'Combined LD comparison incomplete')
    for r in combined:
        s=next(v for v in exported if v['model']==r['model'])
        check(all(r[k]==s[k] for k in r),'Combined comparison differs from original run')
    names=['summary.csv','metrics.csv','target_predictions.csv','inputs/phenotypes.csv',
           'inputs/settings.json','inputs/input_checksums.json','sessionInfo.txt']
    check(all((source/n).is_file() for n in names),'Missing original archive input')
    out=ROOT/'docs/results/cl_ld';out.mkdir(parents=True,exist_ok=True)
    provenance=[]
    for name in names:
        src=source/name;dest=out/'run'/name;dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,dest)
        check(src.read_bytes()==dest.read_bytes(),'Archive copy differs')
        provenance.append(dict(source_file=f'{RUN}/{name}',archive_file=f'run/{name}',
                               sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
    write(out/'summary.csv',exported)
    write(out/'target_predictions.csv',predictions)
    write(out/'provenance.csv',provenance)
    print('Verified and archived 10 LD scores and 1,940 predictions: 86 measured / 108 unmeasured targets per model.')
    print('No models or GWAS run. GWAS-selection results are not included in this export.')


if __name__=='__main__':main()
