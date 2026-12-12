#!/usr/bin/env python3
"""Regional Beagle validation for Ames/Goodman; users run this themselves.
Actions: pilot, ames (explicit target-reference consent), run, score, check-tools.
Original VCFs and phenotype workbooks are never modified.
"""
import argparse
import csv
from collections import Counter
from datetime import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import numpy as np
from arabidopsis_imputation_pilot import score as score_saved_truth
from check_ames_goodman_concordance import decode, read_csv

BASE=Path.home()/'Documents/Research/data/Maize/Ames_Goodman'
GT=np.array(['0/0','0/1','1/1','./.'])

def write_table(path,rows,fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def validate_map(path,chromosome,start,end):
    values=[]
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'):continue
        fields=line.split()
        if len(fields)!=4:raise ValueError('Expected four-column PLINK genetic map')
        if fields[0]!=chromosome:continue
        cm=float(fields[2]);pos=int(fields[3])
        if not np.isfinite(cm) or pos<1:raise ValueError('Invalid map value')
        values.append((pos,cm))
    if len(values)<2 or values[0][0]>start or values[-1][0]<end:raise ValueError('Map must bracket the requested region')
    if any(b[0]<=a[0] or b[1]<a[1] for a,b in zip(values,values[1:])) or values[-1][1]<=values[0][1]:
        raise ValueError('Map coordinates must increase and cM must be nondecreasing with positive span')


def region_records(path, chromosome, start, end):
    """Stream coordinate-sorted VCF. Stop after requested region; don't unpack to disk."""
    process=None
    indexed_dir=os.environ.get('MAIZE_INDEXED_DIR')
    if indexed_dir:
        indexed=Path(indexed_dir)/(f'goodman_chr{chromosome}.bcf' if path.suffix=='.zst' else 'ames.bcf')
        if not indexed.is_file() or not Path(str(indexed)+'.csi').is_file():
            raise FileNotFoundError('Missing indexed input: '+str(indexed))
        process=subprocess.Popen(['bcftools','view','-Ov','-r',f'{chromosome}:{start}-{end}',str(indexed)],stdout=subprocess.PIPE)
        stream=process.stdout
    elif path.suffix=='.zst':
        process=subprocess.Popen(['zstd','-dc',str(path)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
        stream=process.stdout
    else:stream=gzip.open(path,'rb') if path.suffix=='.gz' else path.open('rb')
    previous=None;header=None
    try:
        for line in stream:
            if line.startswith(b'#CHROM'):
                header=[x.decode() for x in line.rstrip().split(b'\t')[9:]]
                if len(header)!=len(set(header)):raise ValueError('Duplicate sample IDs')
                yield header,None
                continue
            if line.startswith(b'#'):continue
            s=line.rstrip(b'\r\n').split(b'\t',9)
            c=s[0].decode()
            if not c.isdigit():raise ValueError('Expected numeric maize chromosome names')
            loc=(int(c),int(s[1]))
            if previous is not None and loc<previous:raise ValueError('Input VCF is not coordinate sorted')
            previous=loc
            if loc>(int(chromosome),end):break
            if c!=chromosome or loc[1]<start:continue
            if header is None:raise ValueError('Missing sample header')
            yield header,s
    finally:
        stream.close()
        if process:
            # This is an intentional regional read; full archives were checked separately.
            process.terminate();process.wait()

def biallelic(ref,alt):
    return ref in 'ACGT' and alt in 'ACGT' and len(ref)==len(alt)==1 and ref!=alt and {ref,alt} not in [{'A','T'},{'C','G'}]

def recode(calls,source_ref,source_alt,dense_ref,dense_alt):
    if (source_ref,source_alt)==(dense_ref,dense_alt):return calls.copy(),'exact'
    if (source_ref,source_alt)==(dense_alt,dense_ref):return np.where(calls>=0,2-calls,-1).astype(np.int8),'swapped'
    return None,'allele_mismatch'

def header(f,ids,chromosome,end):
    f.write('##fileformat=VCFv4.2\n##source=Predictotype_regional_maize_imputation\n')
    f.write(f'##contig=<ID={chromosome},length={end}>\n')
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Observed diploid genotype">\n')
    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')

def write_vcf(path,ids,chrom,end,variants,genotypes,include):
    with path.open('w') as f:
        header(f,ids,chrom,end)
        for i in include:
            p,ref,alt=variants[i]
            prefix=f'{chrom}\t{p}\t{chrom}:{p}:{ref}:{alt}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t'
            f.write(prefix+'\t'.join(GT[genotypes[i]])+'\n')

def masked_anchor_count(n_center, fraction):
    """Keep at least 20 central anchors; permit a small, explicitly flagged holdout."""
    if n_center < 25:
        raise ValueError(f'Only {n_center} compatible central anchors; need at least 25 '
                         '(5 for validation plus 20 retained). Try --end 5000000; '
                         'if necessary use --end 10000000. No samples were dropped.')
    return min(max(5, round(n_center * fraction)), n_center - 20)


def find_tools(a):
    java=shutil.which(a.java);zstd=shutil.which('zstd')
    return dict(java=java,zstd=zstd,beagle_jar=str(a.jar.resolve()),jar_exists=a.jar.is_file(),ready=bool(java and zstd and a.jar.is_file()))

def prepare(a,out):
    controls=read_csv(a.concordance/'goodman_identity_review.csv')
    eligible=sorted(r['target_id'] for r in controls if r['phenotype_status']=='matched_name' and r['identity_review_flag']=='direct_concordance_ge_095')
    source_rows=read_csv(a.concordance/'provisional_plant_height_sources.csv')
    decisions={r['ames_name']:r for r in read_csv(a.concordance/'source_identity_decisions.csv')}
    for r in source_rows:
        if decisions[r['ames_name']]['decision']!='provisional_source_pass' or decisions[r['ames_name']]['representative_library']!=r['representative_library']:
            raise ValueError('Source cohort disagrees with identity decisions')
    source_ids=[r['representative_library'] for r in source_rows]
    if len(source_ids)!=len(set(source_ids)) or not source_ids:raise ValueError('Invalid source manifest')
    rng=random.Random(a.seed)
    excluded=[]
    if a.action=='pilot':
        if len(eligible)<a.holdout+50:raise ValueError('Need at least 50 reference samples after holdout')
        validation=sorted(rng.sample(eligible,a.holdout));reference=sorted(set(eligible)-set(validation))
        cache=np.load(a.concordance/'target_fingerprint.npz');idx={str(s):i for i,s in enumerate(cache['ids'])};g=cache['genotypes']
        for ref in reference:
            for val in validation:
                x,y=g[:,idx[ref]],g[:,idx[val]];v=(x>=0)&(y>=0)
                if v.sum()>=500 and np.mean(x[v]==y[v])>=0.98:
                    excluded.append(dict(reference=ref,validation=val,reason='fingerprint_concordance_ge_098'));break
        reference=sorted(set(reference)-{r['reference'] for r in excluded})
        if len(reference)<50:raise ValueError('Too few reference samples after close-match exclusion')
        donor_ids=rng.sample(source_ids,len(validation))
        required_dense=reference+validation
    else:
        validation=source_ids;reference=eligible;donor_ids=[];required_dense=reference
    qc=Counter();source_sites={};source_seen=Counter()
    print('Reading actual Ames GBS anchors in requested region...',flush=True)
    for ids,s in region_records(a.data_dir/'ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz',a.chromosome,a.start,a.end):
        if s is None:
            lookup={x:i for i,x in enumerate(ids)}
            si=[lookup[x] for x in source_ids];continue
        p=int(s[1]);source_seen[p]+=1
        if source_seen[p]>1:source_sites.pop(p,None);continue
        ref,alt=s[3].decode(),s[4].decode()
        if not biallelic(ref,alt):qc['source_unsupported_or_ambiguous']+=1;continue
        fmt=s[8].split(b':')
        if b'GT' not in fmt:continue
        cells=s[9].split(b'\t')
        if len(cells)!=len(ids):raise ValueError('Malformed source record')
        calls=decode([cells[i] for i in si],fmt.index(b'GT'))
        if np.mean(calls>=0)<a.min_anchor_call_rate:qc['source_low_anchor_call_rate']+=1;continue
        source_sites[p]=(ref,alt,calls)
    print('Reading dense Goodman region; checking alleles and reference-only QC...',flush=True)
    dense={};dense_seen=Counter()
    dense_path=a.data_dir/'Goodman282_AGPv4'/f'hmp321_282_agpv4_chr{a.chromosome}.vcf.zst'
    for ids,s in region_records(dense_path,a.chromosome,a.start,a.end):
        if s is None:
            lookup={x:i for i,x in enumerate(ids)};di=[lookup[x] for x in required_dense];continue
        p=int(s[1]);dense_seen[p]+=1
        if dense_seen[p]>1:dense.pop(p,None);continue
        ref,alt=s[3].decode(),s[4].decode()
        if not biallelic(ref,alt):qc['dense_unsupported_or_ambiguous']+=1;continue
        fmt=s[8].split(b':')
        if b'GT' not in fmt:continue
        cells=s[9].split(b'\t')
        if len(cells)!=len(ids):raise ValueError('Malformed dense record')
        calls=decode([cells[i] for i in di],fmt.index(b'GT'))
        observed=calls[:len(reference)];observed=observed[observed>=0]
        if len(observed)<(1-a.max_missing)*len(reference):qc['reference_missingness']+=1;continue
        af=float(observed.mean()/2) if len(observed) else 0
        if min(af,1-af)<a.maf:qc['reference_maf']+=1;continue
        dense[p]=(ref,alt,calls,af)
    qc['source_duplicate_positions']=sum(n>1 for n in source_seen.values())
    qc['dense_duplicate_positions']=sum(n>1 for n in dense_seen.values())
    variants=[];ref_calls=[];target_calls=[];truth=[];truth_meta=[];anchor_indices=[];all_source_calls=[]
    compatible=[]
    donor_index=[source_ids.index(x) for x in donor_ids]
    masked_anchor_positions=set()
    center=[]
    # Actual Ames validation hides entire observed anchor sites (not reference variants).
    compatible_positions=[]
    for pos,(ref,alt,calls,af) in sorted(dense.items()):
        if pos in source_sites:
            sr,sa,sg=source_sites[pos]
            if recode(sg,sr,sa,ref,alt)[0] is not None:compatible_positions.append(pos)
    if a.action=='ames':
        center=[p for p in compatible_positions if a.start+a.buffer<=p<=a.end-a.buffer]
        n_mask=masked_anchor_count(len(center),a.mask_fraction)
        print(f'Central anchors: {len(center)}; masking {n_mask}; retaining {len(center)-n_mask}',flush=True)
        if n_mask<20:
            print('Warning: fewer than 20 validation sites; treat accuracy estimates as a small regional diagnostic.',flush=True)
        masked_anchor_positions=set(rng.sample(center,n_mask))
    for pos,(ref,alt,calls,af) in sorted(dense.items()):
        i=len(variants);variants.append((pos,ref,alt));ref_calls.append(calls[:len(reference)])
        source_call=None
        if pos in source_sites:
            sr,sa,sg=source_sites[pos];source_call,alignment=recode(sg,sr,sa,ref,alt)
            qc['anchor_'+alignment]+=1
        else:qc['dense_site_absent_from_source']+=1
        if source_call is not None:
            anchor_indices.append(i)
            compatible.append(dict(chromosome=a.chromosome,position=pos,ref=ref,alt=alt,alignment=alignment,ames_observed_calls=int((source_call>=0).sum())))
        if a.action=='pilot':
            dense_truth=calls[len(reference):]
            sparse=np.full(len(validation),-1,dtype=np.int8)
            if source_call is not None:
                mask=source_call[donor_index]>=0;sparse[mask]=dense_truth[mask]
            target_calls.append(sparse)
            score_site=source_call is None and a.start+a.buffer<=pos<=a.end-a.buffer
            observed_truth=dense_truth
        else:
            observed_truth=source_call
            full=source_call if source_call is not None else np.full(len(validation),-1,dtype=np.int8)
            all_source_calls.append(full)
            target_calls.append(np.full(len(validation),-1,dtype=np.int8) if pos in masked_anchor_positions else full)
            score_site=pos in masked_anchor_positions
        if score_site:
            truth.append(observed_truth.copy())
            truth_meta.append(dict(chromosome=a.chromosome,position=pos,marker=f'{a.chromosome}:{pos}:{ref}:{alt}',ref=ref,alt=alt,reference_af=af,reference_maf=min(af,1-af)))
    min_scoring_sites=5 if a.action=='ames' else 20
    if len(anchor_indices)<50 or len(truth)<min_scoring_sites:
        raise ValueError(f'Too few compatible anchors or scoring sites: {len(anchor_indices)} anchors, {len(truth)} scoring sites; '
                         f'need 50 and {min_scoring_sites}. Enlarge the region.')
    ref_calls=np.stack(ref_calls);target_calls=np.stack(target_calls)
    observed_anchor_indices=[i for i in anchor_indices if np.any(target_calls[i]>=0)]
    if len(observed_anchor_indices)<20:raise ValueError('Too few observed masked-input anchors')
    per_sample=(target_calls[observed_anchor_indices]>=0).sum(axis=0)
    if np.any(per_sample<20):raise ValueError('A validation/imputation sample has fewer than 20 observed regional anchors; enlarge the region')
    out.mkdir(parents=True,exist_ok=False)
    write_vcf(out/'reference.unphased.vcf',reference,a.chromosome,a.end,variants,ref_calls,range(len(variants)))
    write_vcf(out/'target.masked.vcf',validation,a.chromosome,a.end,variants,target_calls,observed_anchor_indices)
    if a.action=='ames':write_vcf(out/'ames.observed.vcf',validation,a.chromosome,a.end,variants,np.stack(all_source_calls),anchor_indices)
    np.savez_compressed(out/'hidden_truth.npz',dosage=np.stack(truth),samples=np.array(validation))
    write_table(out/'hidden_sites.csv',truth_meta,list(truth_meta[0]))
    write_table(out/'anchor_alignment.csv',compatible,list(compatible[0]))
    write_table(out/'reference_exclusions.csv',excluded,['reference','validation','reason'])
    roles=[dict(sample=x,role='reference',missingness_donor='') for x in reference]
    roles += [dict(sample=x,role='heldout_validation' if a.action=='pilot' else 'ames_imputation',missingness_donor=donor_ids[i] if donor_ids else '') for i,x in enumerate(validation)]
    write_table(out/'samples.csv',roles,['sample','role','missingness_donor'])
    if a.map:
        validate_map(a.map,a.chromosome,a.start,a.end)
        shutil.copyfile(a.map,out/'region.map');map_note='User-supplied map; must use AGPv4 coordinates and PLINK cM format.'
    else:
        (out/'region.map').write_text(''.join(f'{a.chromosome}\tpos{p}\t{p/1e6*a.cm_per_mb}\t{p}\n' for p in [a.start,a.end]))
        map_note='Uniform cM/Mb approximation for feasibility only; not a measured maize genetic map.'
    settings=dict(mode=a.action,chromosome=a.chromosome,start=a.start,end=a.end,buffer=a.buffer,seed=a.seed,
                  reference_samples=len(reference),validation_samples=len(validation),reference_variants=len(variants),
                  compatible_anchor_variants=len(anchor_indices),central_compatible_anchor_variants=len(center) if a.action=='ames' else None,
                  masked_anchor_variants=len(masked_anchor_positions),small_validation_holdout=a.action=='ames' and len(truth)<20,
                  observed_validation_anchor_variants=len(observed_anchor_indices),hidden_scoring_variants=len(truth),
                  maf=a.maf,max_missing=a.max_missing,min_anchor_call_rate=a.min_anchor_call_rate,mask_fraction=a.mask_fraction,
                  ne=a.ne,threads=a.threads,memory_gb=a.memory_gb,cm_per_mb=a.cm_per_mb,map_note=map_note,
                  target_reference_used=a.action=='ames',qc_counts=dict(qc),concordance=str(a.concordance.resolve()),
                  limitations=['Regional validation only; not whole-genome imputation validation.',
                               'Sample identity and genome build are provisional; regional coordinate/allele compatibility is checked, not independently established by a reference FASTA.',
                               'Pilot uses held-out dense Goodman calls as pseudo-truth, with Ames missingness patterns. It does not measure untyped Ames-site accuracy.',
                               'Ames-mode accuracy uses masked observed GBS anchors only, not observed truth at previously untyped variants.',
                               'Goodman-reference Ames imputation uses evaluation genotypes: transductive, not strictly independent external validation.',
                               'DR2 is estimated quality, not empirical accuracy. No phenotype values are used for imputation.',
                               'Close-match screening reduces but does not prove absence of related references. Original call/imputation history remains a limitation.'])
    (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    shutil.copyfile(__file__,out/Path(__file__).name)
    print(json.dumps(settings,indent=2),flush=True)

def run(a,out):
    cfg=json.loads((out/'settings.json').read_text())
    if cfg['target_reference_used'] and not a.allow_target_reference:raise ValueError('Ames mode requires --allow-target-reference (transductive design)')
    tools=find_tools(a)
    if not tools['ready']:raise ValueError('Missing tools: '+json.dumps(tools))
    jobs=[('phase_reference',['gt='+str(out/'reference.unphased.vcf'),'out='+str(out/'reference.phased'),'impute=false']),
          ('validate',['gt='+str(out/'target.masked.vcf'),'ref='+str(out/'reference.phased.vcf.gz'),'out='+str(out/'imputed'),'impute=true','gp=true'])]
    if cfg['mode']=='ames':jobs.append(('impute_ames',['gt='+str(out/'ames.observed.vcf'),'ref='+str(out/'reference.phased.vcf.gz'),'out='+str(out/'ames.imputed'),'impute=true','gp=true']))
    commands=[]
    for name,parameters in jobs:
        cmd=[tools['java'],f'-Xmx{cfg["memory_gb"]}g','-jar',str(a.jar.resolve())]+parameters+[f'map={out/"region.map"}',f'ne={cfg["ne"]}',f'seed={cfg["seed"]}',f'nthreads={cfg["threads"]}']
        commands.append(dict(stage=name,command=cmd))
    # Refuse overwriting any prior run, even partial console logs. Re-score separately.
    for job in commands:
        if (out/(job['stage']+'.console.log')).exists():raise FileExistsError('Existing run detected; use a fresh output directory or score action')
    (out/'commands.json').write_text(json.dumps(dict(beagle_sha256=hashlib.sha256(a.jar.read_bytes()).hexdigest(),jobs=commands),indent=2)+'\n')
    for job in commands:
        print('Running:',job['stage'],flush=True)
        with (out/(job['stage']+'.console.log')).open('x') as log:
            subprocess.run(job['command'],stdout=log,stderr=subprocess.STDOUT,check=True)
        if job['stage']=='validate':score_saved_truth(out)
    if cfg['mode']=='ames':print('Final regional Ames VCF:',out/'ames.imputed.vcf.gz',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['pilot','ames','run','score','check-tools'],nargs='?',default='pilot')
    p.add_argument('--data-dir',type=Path,default=BASE)
    p.add_argument('--concordance',type=Path,default=BASE/'concordance-20261211-094936')
    p.add_argument('--output',type=Path)
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--allow-target-reference',action='store_true')
    p.add_argument('--jar',type=Path,default=Path.home()/'Documents/software/beagle/beagle.27Feb25.75f.jar')
    p.add_argument('--java',default='/opt/homebrew/opt/openjdk/bin/java')
    p.add_argument('--chromosome',choices=[str(i) for i in range(1,11)],default='1')
    p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=3000000)
    p.add_argument('--buffer',type=int,default=1000000)
    p.add_argument('--holdout',type=int,default=40);p.add_argument('--seed',type=int,default=123)
    p.add_argument('--maf',type=float,default=.01);p.add_argument('--max-missing',type=float,default=.05)
    p.add_argument('--min-anchor-call-rate',type=float,default=.10)
    p.add_argument('--mask-fraction',type=float,default=.10)
    p.add_argument('--map',type=Path);p.add_argument('--cm-per-mb',type=float,default=1.)
    p.add_argument('--ne',type=int,default=100000);p.add_argument('--threads',type=int,default=4)
    p.add_argument('--memory-gb',type=int,default=8)
    a=p.parse_args()
    if a.action=='check-tools':print(json.dumps(find_tools(a),indent=2));return
    if a.action in ['run','score']:
        if not a.output or not (a.output/'settings.json').is_file():p.error('Specify --output pointing to a prepared run')
        if a.action=='run':run(a,a.output.resolve())
        else:score_saved_truth(a.output.resolve())
        return
    if a.action=='ames' and not a.allow_target_reference:p.error('Ames imputation requires --allow-target-reference: Goodman evaluation genotypes are the reference')
    if not (a.start>=1 and a.end-a.start>2*a.buffer and 0<=a.buffer and a.end-a.start<20000000 and
            a.holdout>=2 and 0<a.maf<.5 and 0<=a.max_missing<1 and 0<a.min_anchor_call_rate<=1 and
            0<a.mask_fraction<.5 and a.cm_per_mb>0 and a.ne>0 and a.threads>0 and a.memory_gb>0):p.error('Invalid controls; this regional script is limited to 20 Mb')
    if a.map and not a.map.is_file():p.error('Map file missing')
    if not a.prepare_only and not find_tools(a)['ready']:p.error('Tools missing; run check-tools or use --prepare-only')
    out=(a.output or a.data_dir/(f'maize-{a.action}-imputation-'+datetime.now().strftime('%Y%m%d-%H%M%S'))).resolve()
    if out.exists():p.error('Output directory already exists; use a new path')
    print('Output directory:',out,flush=True)
    prepare(a,out)
    if not a.prepare_only:run(a,out)

if __name__=='__main__':main()
