#!/usr/bin/env python3
"""Export aligned regional Ames DS / Goodman observed GT; never fit models."""
import argparse
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path
import numpy as np

BASE=Path.home()/'Documents/Research/data/Maize/Ames_Goodman'
GT={'0/0':0,'0|0':0,'0/1':1,'1/0':1,'0|1':1,'1|0':1,'1/1':2,'1|1':2}

def rows(path):
    with path.open() as f:return list(csv.DictReader(f))

def table(path, data, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)

def vcf(path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt') as f:
        ids=None;seen=set()
        for line in f:
            if line.startswith('##'):continue
            s=line.rstrip('\r\n').split('\t')
            if s[0]=='#CHROM':
                ids=s[9:]
                if not ids or len(set(ids))!=len(ids):raise ValueError('Missing/duplicate VCF sample IDs')
                yield ids,None;continue
            if ids is None or len(s)!=9+len(ids):raise ValueError('Malformed VCF')
            loc=(s[0],int(s[1]))
            if loc in seen:raise ValueError('Duplicate VCF position')
            seen.add(loc);yield ids,s

def aligned_target(gt,ref,alt,target_ref,target_alt):
    if (ref,alt)==(target_ref,target_alt):return gt
    if (ref,alt)==(target_alt,target_ref):return 2-gt
    raise ValueError('Source/target allele mismatch')

def prepare(imputation,audit,concordance,output,min_dr2):
    if output.exists():raise FileExistsError('Use a new output directory')
    if not 0<=min_dr2<=1:raise ValueError('DR2 must be between zero and one')
    cfg=json.loads((imputation/'settings.json').read_text())
    if cfg['mode']!='ames' or cfg['target_reference_used'] is not True:raise ValueError('Expected acknowledged Ames transductive imputation')
    source_rows=rows(concordance/'provisional_plant_height_sources.csv')
    decisions={r['ames_name']:r for r in rows(concordance/'source_identity_decisions.csv')}
    source={r['representative_library']:r for r in source_rows}
    if len(source)!=len(source_rows):raise ValueError('Repeated source library')
    for r in source_rows:
        d=decisions[r['ames_name']]
        if d['decision']!='provisional_source_pass' or d['representative_library']!=r['representative_library']:raise ValueError('Source identity cohort changed')
    review={r['target_id']:r for r in rows(concordance/'goodman_identity_review.csv')}
    target_ph={r['vcf_sample_id']:r for r in rows(audit/'goodman_phenotype_matches.csv')}
    eligible={s for s,r in review.items() if r['phenotype_status']=='matched_name' and r['identity_review_flag']=='direct_concordance_ge_095'}
    reference={};target_ids=None
    for ids,s in vcf(imputation/'reference.unphased.vcf'):
        if s is None:
            target_ids=ids
            if set(ids)!=eligible:raise ValueError('Imputation reference differs from strict eligible target cohort')
            continue
        fmt=s[8].split(':');idx=fmt.index('GT')
        g=np.array([GT.get(x.split(':')[idx],np.nan) for x in s[9:]],dtype=np.float32)
        reference[(s[0],int(s[1]))]=(s[3],s[4],g)
    x=[];t=[];markers=[];qc=[];source_ids=None
    for ids,s in vcf(imputation/'ames.imputed.vcf.gz'):
        if s is None:
            source_ids=ids
            if set(ids)!=set(source):raise ValueError('Imputed Ames IDs differ from provisional source cohort')
            if set(ids)&set(target_ids):raise ValueError('Source and target IDs overlap')
            continue
        loc=(s[0],int(s[1]));entry=reference.get(loc)
        if entry is None:raise ValueError('Imputed site absent from prepared reference')
        if s[0]!=str(cfg['chromosome']) or not cfg['start']<=int(s[1])<=cfg['end']:raise ValueError('Unexpected region')
        g=aligned_target(entry[2],s[3],s[4],entry[0],entry[1])
        info=dict(z.split('=',1) for z in s[7].split(';') if '=' in z)
        try:dr2=float(info.get('DR2','nan'))
        except ValueError:dr2=float('nan')
        reason='kept' if math.isfinite(dr2) and dr2>=min_dr2 else 'missing_or_low_estimated_dr2'
        marker=f'{s[0]}:{s[1]}:{s[3]}:{s[4]}'
        qc.append(dict(marker=marker,estimated_DR2=dr2 if math.isfinite(dr2) else '',reason=reason))
        if reason!='kept':continue
        fmt=s[8].split(':')
        if 'DS' not in fmt:raise ValueError('Final Ames VCF must contain DS')
        idx=fmt.index('DS');values=[]
        for cell in s[9:]:
            value=cell.split(':')[idx]
            values.append(np.nan if value=='.' else float(value))
        values=np.array(values,dtype=np.float32)
        if np.any(np.isinf(values)) or np.any(values[np.isfinite(values)]<0) or np.any(values[np.isfinite(values)]>2):raise ValueError('Invalid dosage')
        x.append(values);t.append(g)
        markers.append(dict(marker=marker,chromosome=s[0],position=int(s[1]),ref=s[3],alt=s[4]))
    if len(qc)!=len(reference):raise ValueError('Final imputation/reference site counts disagree')
    if len(markers)<2:raise ValueError('Fewer than two variants pass DR2; inspect QC rather than silently relaxing')
    phenotypes=[]
    for sample in source_ids:
        r=source[sample];phenotypes.append(dict(sample=sample,accession=r['ames_name'],PH=float(r['PH']),role='source_train'))
    for sample in target_ids:
        r=target_ph[sample]
        if r['status']!='matched_name':raise ValueError('Ambiguous target phenotype')
        phenotypes.append(dict(sample=sample,accession=r['phenotype_names'],PH=float(r['PH']),role='target_test'))
    if not all(math.isfinite(r['PH']) for r in phenotypes):raise ValueError('Nonfinite PH')
    matrix=np.concatenate([np.stack(x).T,np.stack(t).T],axis=0)
    output.mkdir(parents=True)
    with (output/'genotypes.tsv').open('w') as f:
        f.write('sample\t'+'\t'.join(r['marker'] for r in markers)+'\n')
        for r,values in zip(phenotypes,matrix):
            f.write(r['sample']+'\t'+'\t'.join('NA' if np.isnan(v) else format(float(v),'.7g') for v in values)+'\n')
    table(output/'phenotypes.csv',phenotypes,['sample','accession','PH','role'])
    table(output/'map.csv',markers,['marker','chromosome','position','ref','alt'])
    table(output/'imputation_quality_qc.csv',qc,['marker','estimated_DR2','reason'])
    manifest=dict(design='regional_transductive_Ames_to_Goodman',trait='PH',imputation=str(imputation.resolve()),
                  source_accessions=len(source_ids),target_accessions=len(target_ids),variants_before_dr2=len(qc),variants_after_dr2=len(markers),
                  min_estimated_dr2=min_dr2,quality_counts=dict(Counter(r['reason'] for r in qc)),
                  region={k:cfg[k] for k in ['chromosome','start','end']},target_genotypes='Observed GT from reference.unphased.vcf; missing retained as NA',
                  source_genotypes='DS from final all-anchor ames.imputed.vcf.gz; not the masked validation VCF',
                  target_reference_overlap=len(target_ids),gwas=False,ld_pruning=False,
                  limitations=['All evaluated Goodman genotypes served as the imputation reference; not independent external validation.',
                               'DR2 is estimated imputation quality, not measured accuracy at untyped sites.',
                               'Identity screening is provisional; BLUP construction/shared trial effects remain to be reviewed.',
                               'Source-only preprocessing follows in R; target outcomes must be withheld from model fitting.'])
    (output/'export_complete.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest,indent=2))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--imputation',type=Path,default=BASE/'maize-ames-imputation-20261211-110328')
    p.add_argument('--audit',type=Path,default=BASE/'sample-matching-20261211-094453')
    p.add_argument('--concordance',type=Path,default=BASE/'concordance-20261211-094936')
    p.add_argument('--output',type=Path,required=True);p.add_argument('--min-dr2',type=float,default=.8)
    a=p.parse_args();prepare(a.imputation,a.audit,a.concordance,a.output,a.min_dr2)
if __name__=='__main__':main()
