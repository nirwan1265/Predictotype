"""Regional SAP-to-Lasky imputation validation after reciprocal SNP liftover.

No phenotype models are fitted. Validation includes held-out SAP genotypes at
untyped sites and masked observed Lasky anchors. Final target imputation is not
performed by this script. Inputs and completed outputs are never overwritten.
"""
import argparse
import csv
import gzip
import json
import os
from collections import Counter
from pathlib import Path
import subprocess

import numpy as np
from arabidopsis_imputation_pilot import score

DATA=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data')
ENV=Path('/usr/local/usrapps/maize/ntanduk/maize-impute/bin')


def samples(path,bcftools):
    result=subprocess.run([str(bcftools),'query','-l',str(path)],capture_output=True,text=True,check=True)
    ids=result.stdout.splitlines()
    if not ids or len(ids)!=len(set(ids)):raise ValueError('Missing or duplicate sample IDs')
    return ids


def region(path,chrom,start,end,bcftools,log):
    command=[str(bcftools),'query','-r',f'{chrom}:{start}-{end}','-f','%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n',str(path)]
    with log.open('w') as errors:
        process=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=errors,text=True)
        try:
            for line in process.stdout:yield line.rstrip('\r\n').split('\t')
        finally:
            process.stdout.close()
            if process.poll() is None:process.wait()
            if process.returncode:raise RuntimeError('VCF query failed; inspect '+str(log))


def decode(cells):
    result=np.full(len(cells),-1,dtype=np.int8)
    for i,cell in enumerate(cells):
        gt=cell.replace('|','/').split('/')
        if len(gt)==2 and all(v in ('0','1') for v in gt):result[i]=int(gt[0])+int(gt[1])
    return result


def write_vcf(path,ids,chrom,length,positions,alleles,calls):
    tokens=np.array(['0/0','0/1','1/1','./.'])
    with path.open('w') as f:
        f.write(f'##fileformat=VCFv4.2\n##contig=<ID={chrom},length={length}>\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Diploid genotype">\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')
        for pos,g in zip(positions,calls):
            ref,alt=alleles[int(pos)]
            f.write(f'{chrom}\t{pos}\t{chrom}:{pos}:{ref}:{alt}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t'+'\t'.join(tokens[g])+'\n')


def run_beagle(a,out,name,args):
    command=[str(a.java),f'-Xmx{a.memory_gb}g','-jar',str(a.jar),*args,
             'map='+str((a.output/'region.map').resolve()),'ne='+str(a.ne),
             'seed='+str(a.seed),'nthreads='+str(a.threads)]
    (out/(name+'_command.json')).write_text(json.dumps(command,indent=2)+'\n')
    print('Running '+str(out)+' '+name,flush=True)
    with (out/(name+'_console.log')).open('w') as f:subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,check=True)


def validate(a,name,source_ids,ref_indices,validation_ids,positions,alleles,G,anchor_calls,anchor_positions):
    out=a.output/name;out.mkdir()
    ref=G[:,ref_indices];observed=ref>=0
    missing=1-observed.mean(axis=1)
    af=np.divide(np.where(observed,ref,0).sum(axis=1),2*observed.sum(axis=1),
                 out=np.zeros(len(ref),float),where=observed.sum(axis=1)>0)
    observed_n=observed.sum(axis=1)
    second=np.divide(np.where(observed,ref.astype(float)**2,0).sum(axis=1),observed_n,
                     out=np.zeros(len(ref),float),where=observed_n>0)
    variance=second-(2*af)**2
    keep=(missing<=a.max_missing)&(np.minimum(af,1-af)>=a.maf)&(variance>1e-12)
    positions=positions[keep];G=G[keep];ref=ref[keep];af=af[keep]
    if len(positions)<100:raise ValueError('Too few reference-QC SNPs in '+name)
    anchor_lookup={int(p):i for i,p in enumerate(anchor_positions)}
    observed_positions=np.array([p for p in positions if int(p) in anchor_lookup])
    central=lambda p:a.start+a.buffer<=int(p)<=a.end-a.buffer
    if name=='heldout_sap':
        scoring=[i for i,p in enumerate(positions) if int(p) not in anchor_lookup and central(p)]
        validation=G[:,a.holdout_indices]
        calls=[]
        for pos in observed_positions:
            g=validation[np.where(positions==pos)[0][0]].copy()
            # Reproduce missingness from actual Lasky accessions at retained anchors.
            g[anchor_calls[anchor_lookup[int(pos)],a.pattern_indices]<0]=-1
            calls.append(g)
        hidden=set()
    else:
        central_anchors=[int(p) for p in observed_positions if central(p)]
        if len(central_anchors)<30:raise ValueError('Too few target anchors for masking')
        rng=np.random.default_rng(a.seed)
        hidden=set(map(int,rng.choice(central_anchors,max(3,round(.1*len(central_anchors))),replace=False)))
        scoring=[i for i,p in enumerate(positions) if int(p) in hidden]
        calls=[anchor_calls[anchor_lookup[int(p)],a.target_indices].copy() for p in observed_positions if int(p) not in hidden]
    written_positions=[int(p) for p in observed_positions if int(p) not in hidden]
    if len(written_positions)<20 or len(scoring)<20:raise ValueError('Too few anchors or evaluation sites')
    if name=='heldout_sap':truth=G[scoring][:,a.holdout_indices]
    else:truth=np.stack([anchor_calls[anchor_lookup[int(positions[i])],a.target_indices] for i in scoring])
    # Exclude sites without an observed validation genotype from the score set.
    informative=(truth>=0).any(axis=1);truth=truth[informative]
    scoring=np.array(scoring)[informative]
    if len(scoring)<20:raise ValueError('Too few observed truth sites')
    np.savez_compressed(out/'hidden_truth.npz',dosage=truth,samples=np.array(validation_ids))
    meta=[dict(chromosome=a.chromosome,position=int(positions[i]),marker=str(positions[i]),
               ref=alleles[int(positions[i])][0],alt=alleles[int(positions[i])][1],
               reference_af=float(af[i]),reference_maf=float(min(af[i],1-af[i]))) for i in scoring]
    with (out/'hidden_sites.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(meta[0]),lineterminator='\n');w.writeheader();w.writerows(meta)
    reference_ids=[source_ids[i] for i in ref_indices]
    if set(reference_ids)&set(validation_ids):raise ValueError('Reference/validation sample overlap')
    write_vcf(out/'reference.vcf',reference_ids,a.chromosome,a.chromosome_length,positions,alleles,ref)
    write_vcf(out/'target.vcf',validation_ids,a.chromosome,a.chromosome_length,written_positions,alleles,calls)
    settings=dict(mode=name,reference_samples=len(reference_ids),validation_samples=len(validation_ids),
                  reference_snps=len(positions),observed_anchors=len(written_positions),hidden_sites=len(scoring),
                  maf=a.maf,max_missing=a.max_missing,seed=a.seed,ne=a.ne,cm_per_mb=a.cm_per_mb,
                  interpretation='Held-out SAP untyped-site pseudo-truth with Lasky anchor pattern' if name=='heldout_sap' else 'Masked observed Lasky anchors, not untyped-site accuracy',
                  limitations=['Single region and split.','Uniform genetic map is an approximation.',
                               'Input-call upstream imputation history is unknown.',
                               'SAP input was already MAF-filtered using its full original cohort.',
                               'Exact-prefix aliases excluded; unidentified aliases/relatives remain possible.',
                               'DR2 is model-estimated quality, not empirical accuracy.'])
    (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    if a.prepare_only:return
    run_beagle(a,out,'phase',['gt='+str((out/'reference.vcf').resolve()),'out='+str((out/'reference.phased').resolve())])
    run_beagle(a,out,'impute',['gt='+str((out/'target.vcf').resolve()),'ref='+str((out/'reference.phased.vcf.gz').resolve()),
                             'out='+str((out/'imputed').resolve()),'impute=true','gp=true'])
    score(out)


def main(a):
    report=json.loads((a.liftover/'report.json').read_text())
    if not report['coordinate_evidence_gate']:raise ValueError('Liftover coordinate evidence gate did not pass')
    if not (a.start>=1 and a.end-a.start>2*a.buffer and a.buffer>=0):raise ValueError('Invalid scoring interval')
    if a.output.exists():raise FileExistsError('Use a fresh output directory')
    a.output.mkdir(parents=True)
    mapping={}
    with gzip.open(a.liftover/'mapping.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            if row['chromosome']==a.chromosome and a.start<=int(row['position'])<=a.end:
                mapping[int(row['source_position'])]=row
    if not mapping:raise ValueError('No lifted variants in pilot region')
    source_ids=samples(a.sap,a.bcftools);target_ids=samples(a.target,a.bcftools)
    exclusions=[s for s in target_ids if s.split('.')[0] in set(source_ids)]
    eligible=[i for i,s in enumerate(target_ids) if s not in exclusions]
    rng=np.random.default_rng(a.seed)
    a.target_indices=np.sort(rng.choice(eligible,min(a.targets,len(eligible)),replace=False))
    a.holdout_indices=np.sort(rng.choice(len(source_ids),a.holdout,replace=False))
    a.pattern_indices=rng.choice(a.target_indices,a.holdout,replace=True)
    source={};duplicate=set();qc=Counter()
    for row in region(a.sap,a.chromosome,a.start,a.end,a.bcftools,a.output/'source_query.log'):
        pos=int(row[1]);ref,alt=row[2:4]
        if len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt or {ref,alt} in ({'A','T'},{'C','G'}):
            qc['unsupported_or_strand_ambiguous_source']+=1;continue
        if pos in source:duplicate.add(pos)
        source[pos]=(ref,alt,decode(row[4:]))
    for p in duplicate:source.pop(p,None)
    anchors={};aliases=[];target_duplicates=set()
    old_chr=a.target_chromosome or str(int(a.chromosome[3:]))
    for row in region(a.target,old_chr,min(mapping),max(mapping),a.bcftools,a.output/'target_query.log'):
        original=int(row[1]);r=mapping.get(original)
        if r is None or (row[2],row[3])!=(r['source_ref'],r['source_alt']):continue
        pos=int(r['position'])
        if pos not in source or source[pos][:2]!=(r['ref'],r['alt']):qc['not_in_source_or_allele_mismatch']+=1;continue
        g=decode(row[4:])
        if int(r['swap_genotype_alleles']):g=np.where(g>=0,2-g,-1).astype(np.int8)
        if (g>=0).mean()<.1:qc['low_target_anchor_call_rate']+=1;continue
        if pos in anchors:target_duplicates.add(pos)
        anchors[pos]=g
    for p in target_duplicates:anchors.pop(p,None)
    if len(anchors)<30:raise ValueError('Too few compatible regional anchors')
    anchor_positions=np.array(sorted(anchors));anchor_calls=np.stack([anchors[int(p)] for p in anchor_positions])
    for tid in exclusions:
        si=source_ids.index(tid.split('.')[0]);ti=target_ids.index(tid)
        x=np.array([source[int(p)][2][si] for p in anchor_positions]);y=anchor_calls[:,ti];ok=(x>=0)&(y>=0)
        aliases.append(dict(target_id=tid,source_id=source_ids[si],called_pairs=int(ok.sum()),
                            concordance=float(np.mean(x[ok]==y[ok])) if ok.any() else None))
    if aliases:
        with (a.output/'alias_concordance.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(aliases[0]),lineterminator='\n');w.writeheader();w.writerows(aliases)
    positions=np.array(sorted(source));G=np.stack([source[int(p)][2] for p in positions]);alleles={p:v[:2] for p,v in source.items()}
    a.chromosome_length=int(a.length)
    (a.output/'region.map').write_text(f'{a.chromosome}\tstart\t0\t{a.start}\n{a.chromosome}\tend\t{(a.end-a.start)/1e6*a.cm_per_mb}\t{a.end}\n')
    (a.output/'preparation.json').write_text(json.dumps(dict(chromosome=a.chromosome,start=a.start,end=a.end,
        source_samples=len(source_ids),target_samples=len(target_ids),potential_aliases_excluded=len(exclusions),
        selected_target_samples=len(a.target_indices),source_unambiguous_snps=len(positions),compatible_anchors=len(anchors),
        qc=dict(qc),genome_build='Sorghum_bicolor_NCBIv3',phenotypes_used=False),indent=2)+'\n')
    ref=np.array([i for i in range(len(source_ids)) if i not in a.holdout_indices])
    validate(a,'heldout_sap',source_ids,ref,[source_ids[i] for i in a.holdout_indices],positions,alleles,G,anchor_calls,anchor_positions)
    validate(a,'masked_lasky',source_ids,np.arange(len(source_ids)),[target_ids[i] for i in a.target_indices],positions,alleles,G,anchor_calls,anchor_positions)
    (a.output/'complete.json').write_text(json.dumps(dict(prepared_only=a.prepare_only,phenotype_models_fitted=False))+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sap',type=Path,default=DATA/'SAP/SAP_bialleles_MAF_0.05.vcf.gz')
    p.add_argument('--target',type=Path,default=DATA/'Lasky2015/vcf/sorghum_lasky_allchrom2.vcf.gz')
    p.add_argument('--target-chromosome',help='Actual chromosome label in the target VCF/BCF')
    p.add_argument('--liftover',type=Path,default=Path('sorghum-lipids-work/liftover-01'))
    p.add_argument('--chromosome',default='Chr01');p.add_argument('--length',type=int,default=80884392)
    p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=6000000)
    p.add_argument('--buffer',type=int,default=1000000)
    p.add_argument('--holdout',type=int,default=80);p.add_argument('--targets',type=int,default=300)
    p.add_argument('--maf',type=float,default=.01);p.add_argument('--max-missing',type=float,default=.05)
    p.add_argument('--seed',type=int,default=123);p.add_argument('--ne',type=int,default=100000)
    p.add_argument('--cm-per-mb',type=float,default=1.)
    p.add_argument('--bcftools',type=Path,default=ENV/'bcftools')
    p.add_argument('--java',type=Path,default=ENV/'java')
    p.add_argument('--jar',type=Path,default=Path('/share/maize/ntanduk/imputation/software/beagle.27Feb25.75f.jar'))
    p.add_argument('--threads',type=int,default=4);p.add_argument('--memory-gb',type=int,default=8)
    p.add_argument('--prepare-only',action='store_true');p.add_argument('--output',type=Path,required=True)
    main(p.parse_args())
