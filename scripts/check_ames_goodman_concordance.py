#!/usr/bin/env python3
"""Phenotype-blind fingerprint screen; no model fitting or full-genome SNP QC.
Uses spaced biallelic non-strand-ambiguous SNPs, observed diploid GT only.
Thresholds are operational screening rules, not proof of biological identity.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
os.environ.setdefault('OMP_NUM_THREADS', '4')
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime
import gzip
import json
from pathlib import Path
import subprocess
import time
import numpy as np

GT = {b'0/0':0,b'0|0':0,b'0/1':1,b'1/0':1,b'0|1':1,b'1|0':1,b'1/1':2,b'1|1':2}

def read_csv(path):
    with path.open() as f:return list(csv.DictReader(f))

def write_csv(path, rows, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)

def decode(fields, gt_index=0):
    return np.fromiter((GT.get(x.split(b':')[gt_index],-1) for x in fields),dtype=np.int8,count=len(fields))

def screen(concordance, n, homo_concordance, homo_n, nchrom):
    if n<500 or nchrom<5:return 'insufficient_overlap'
    if concordance>=0.98:return 'high_concordance_candidate'
    if concordance>=0.95 or (homo_n>=500 and homo_concordance>=0.99):return 'possible_match_review'
    return 'not_high_concordance'

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-dir',type=Path,default=Path.home()/'Documents/Research/data/Maize/Ames_Goodman')
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--output',type=Path)
    p.add_argument('--spacing-bp',type=int,default=100000)
    p.add_argument('--min-call-rate',type=float,default=0.15)
    p.add_argument('--min-maf',type=float,default=0.10)
    args=p.parse_args();base=args.data_dir.resolve()
    out=args.output or base/('concordance-'+datetime.now().strftime('%Y%m%d-%H%M%S'))
    out.mkdir(parents=True,exist_ok=False)
    print('Output directory:',out,flush=True)
    libraries=read_csv(args.audit/'ames_library_matches.csv')
    bridges=read_csv(args.audit/'goodman_public_gbs_bridge.csv')
    # Include direct GBS phenotype-name matches for the three unresolved target aliases.
    alias_names={'HY','IL677A','YU796_NS'}
    needed={r['vcf_sample_id'] for r in libraries}|{r['public_gbs_id'] for r in bridges}
    source_file=base/'ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz'
    positions=[];genotypes=[];used_bins=set();qc=Counter();duplicate_positions=set();seen_selected=set();position_counts=Counter()
    started=time.time()
    with gzip.open(source_file,'rb') as f:
        for line in f:
            if line.startswith(b'#CHROM'):
                all_ids=line.rstrip().split(b'\t')[9:]
                ids=[x.decode() for x in all_ids]
                needed.update(s for s in ids if s.rsplit(':',1)[0].upper() in alias_names)
                indices=[i for i,s in enumerate(ids) if s in needed]
                source_ids=[ids[i] for i in indices]
                if set(source_ids)!=needed:raise ValueError('Requested GBS sample absent')
                ames_columns=np.array([i for i,s in enumerate(source_ids) if s in {r['vcf_sample_id'] for r in libraries}],dtype=int)
                print('GBS libraries retained for identity audit:',len(indices),flush=True)
                continue
            if line.startswith(b'#'):continue
            qc['source_records_scanned']+=1
            s=line.rstrip(b'\r\n').split(b'\t',9)
            chrom=s[0].decode();pos=int(s[1]);loc=(chrom,pos)
            position_counts[loc]+=1
            if position_counts[loc]>1:duplicate_positions.add(loc)
            region=(chrom,pos//args.spacing_bp)
            if region in used_bins:continue
            ref,alt=s[3],s[4]
            if chrom not in {str(i) for i in range(1,11)}:continue
            if ref not in [b'A',b'C',b'G',b'T'] or alt not in [b'A',b'C',b'G',b'T'] or ref==alt:continue
            if {ref,alt} in [{b'A',b'T'},{b'C',b'G'}]:continue
            fmt=s[8].split(b':')
            if b'GT' not in fmt:continue
            calls=s[9].split(b'\t')
            if len(calls)!=len(ids):raise ValueError('Malformed source record')
            g=decode([calls[i] for i in indices],fmt.index(b'GT'))
            observed=g[ames_columns];observed=observed[observed>=0]
            if len(observed)<args.min_call_rate*len(ames_columns):continue
            af=observed.sum()/(2*len(observed));maf=min(af,1-af)
            if maf<args.min_maf:continue
            positions.append((chrom,pos,ref.decode(),alt.decode(),s[2].decode(),float(maf)))
            genotypes.append(g);used_bins.add(region);seen_selected.add(loc)
            if len(positions)%2000==0:print('Source fingerprint sites:',len(positions),'at',chrom,pos,flush=True)
    keep=[i for i,r in enumerate(positions) if (r[0],r[1]) not in duplicate_positions]
    positions=[positions[i] for i in keep];source=np.stack([genotypes[i] for i in keep]);del genotypes
    qc['source_duplicate_positions_detected']=len(duplicate_positions)
    qc['selected_duplicate_positions_removed']=len(seen_selected & duplicate_positions)
    del position_counts
    np.savez_compressed(out/'source_fingerprint.npz',genotypes=source,ids=np.array(source_ids),positions=np.array(positions,dtype=str))
    print('Source fingerprint complete:',len(positions),'sites;',round(time.time()-started),'seconds',flush=True)
    targets=read_csv(args.audit/'goodman_phenotype_matches.csv');target_ids=[r['vcf_sample_id'] for r in targets]
    target=np.full((len(positions),len(target_ids)),-1,dtype=np.int8)
    present=np.zeros(len(positions),dtype=bool)
    match_status=['not_present_in_target']*len(positions)
    bychrom=defaultdict(dict)
    for i,r in enumerate(positions):bychrom[r[0]][r[1]]=i
    def extract_chromosome(chrom):
        lookup=bychrom[str(chrom)];found={};status={};counts=Counter()
        z=subprocess.Popen(['zstd','-dc',str(base/'Goodman282_AGPv4'/f'hmp321_282_agpv4_chr{chrom}.vcf.zst')],stdout=subprocess.PIPE)
        try:
            for line in z.stdout:
                if line.startswith(b'#CHROM'):
                    got=[x.decode() for x in line.rstrip().split(b'\t')[9:]]
                    if got!=target_ids:raise ValueError('Target sample order changed')
                    continue
                if line.startswith(b'#'):continue
                fields=line.split(b'\t',3);pos=int(fields[1]);counts['records']+=1
                if pos not in lookup:continue
                i=lookup[pos]
                if fields[0].decode()!=str(chrom):raise ValueError('Unexpected target chromosome')
                if i in status:
                    status[i]='duplicate_target_position';found.pop(i,None);continue
                s=line.rstrip(b'\r\n').split(b'\t');ref,alt=s[3].decode(),s[4].decode();r=positions[i]
                if (ref,alt)==(r[2],r[3]):flip=False
                elif (ref,alt)==(r[3],r[2]):flip=True
                else:status[i]='allele_mismatch';continue
                fmt=s[8].split(b':')
                if b'GT' not in fmt:status[i]='missing_GT';continue
                g=decode(s[9:],fmt.index(b'GT'))
                if len(g)!=len(target_ids):raise ValueError('Malformed target record')
                if flip:g=np.where(g>=0,2-g,-1).astype(np.int8)
                status[i]='alleles_swapped' if flip else 'exact_alleles';found[i]=g
            if z.wait()!=0:raise RuntimeError('zstd decompression failed')
        except BaseException:
            z.kill();z.wait();raise
        finally:z.stdout.close()
        print('Chromosome',chrom,'shared fingerprint sites:',len(found),'records scanned:',counts['records'],flush=True)
        return found,status
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures=[pool.submit(extract_chromosome,c) for c in range(1,11)]
        for future in as_completed(futures):
            found,status=future.result()
            for i,g in found.items():target[i]=g;present[i]=True
            for i,s in status.items():match_status[i]=s
    np.savez_compressed(out/'target_fingerprint.npz',genotypes=target,ids=np.array(target_ids),present=present)
    marker_rows=[dict(chromosome=r[0],position=r[1],source_ref=r[2],source_alt=r[3],source_id=r[4],source_audit_maf=r[5],target_match=match_status[i]) for i,r in enumerate(positions)]
    write_csv(out/'fingerprint_markers.csv',marker_rows,list(marker_rows[0]))
    qc.update(Counter(match_status));qc['source_fingerprint_sites']=len(positions);qc['shared_fingerprint_sites']=int(present.sum())
    chromosomes=np.array([r[0] for r in positions]);source_index={s:i for i,s in enumerate(source_ids)};target_index={s:i for i,s in enumerate(target_ids)}
    def pair_metrics(a,b):
        valid=(a>=0)&(b>=0);n=int(valid.sum());hom=valid&(a!=1)&(b!=1);nh=int(hom.sum())
        concord=float(np.mean(a[valid]==b[valid])) if n else float('nan')
        hc=float(np.mean(a[hom]==b[hom])) if nh else float('nan')
        nc=len(set(chromosomes[valid]))
        return dict(n_joint=n,n_chromosomes=nc,concordance=concord,n_joint_homozygous=nh,homozygous_concordance=hc,screen=screen(concord,n,hc,nh,nc))
    groups=defaultdict(list)
    for r in libraries:groups[r['phenotype_name']].append(r)
    repeated=[];group_status={};representatives={};libqc=[]
    for name,rows in groups.items():
        pairs=[]
        for j,r in enumerate(rows):
            g=source[:,source_index[r['vcf_sample_id']]];n=int((g>=0).sum());nc=len(set(chromosomes[g>=0]))
            libqc.append(dict(ames_name=name,vcf_sample_id=r['vcf_sample_id'],source_status=r['status'],n_called=n,call_rate=n/len(g),n_chromosomes=nc,heterozygous_fraction=float(np.mean(g[g>=0]==1)) if n else float('nan')))
            for q in rows[:j]:
                m=pair_metrics(g,source[:,source_index[q['vcf_sample_id']]])
                repeated.append(dict(ames_name=name,library_a=r['vcf_sample_id'],library_b=q['vcf_sample_id'],**m));pairs.append(m)
        eligible=[r for r in rows if (source[:,source_index[r['vcf_sample_id']]]>=0).sum()>=500 and len(set(chromosomes[source[:,source_index[r['vcf_sample_id']]]>=0]))>=5]
        if not eligible:status='insufficient_calls'
        elif pairs and any(m['screen']=='insufficient_overlap' for m in pairs):status='replicate_overlap_insufficient'
        elif pairs and any(m['concordance']<0.98 for m in pairs):status='replicate_conflict_review'
        else:status='concordant_replicates' if pairs else 'single_library'
        group_status[name]=status
        if eligible and status in ['single_library','concordant_replicates']:
            representatives[name]=max(eligible,key=lambda r:((source[:,source_index[r['vcf_sample_id']]]>=0).sum(),r['vcf_sample_id']))['vcf_sample_id']
    write_csv(out/'library_qc.csv',libqc,list(libqc[0]))
    metrics=['n_joint','n_chromosomes','concordance','n_joint_homozygous','homozygous_concordance','screen']
    write_csv(out/'repeated_library_pairs.csv',repeated,['ames_name','library_a','library_b']+metrics)
    controls=[]
    for r in bridges:
        controls.append(dict(**r,**pair_metrics(source[:,source_index[r['public_gbs_id']]],target[:,target_index[r['target_vcf_id']]])))
    write_csv(out/'metadata_bridge_concordance.csv',controls,list(bridges[0])+metrics)
    # All retained source libraries versus ALL dense targets, including unscored ones.
    a=source[present,:];b=target[present,:]
    valid_a=(a>=0).astype(np.float32);valid_b=(b>=0).astype(np.float32)
    n=valid_a.T@valid_b
    same=sum((a==g).astype(np.float32).T@(b==g).astype(np.float32) for g in [0,1,2])
    concord=np.divide(same,n,out=np.zeros_like(same),where=n>0)
    hna=((a==0)|(a==2)).astype(np.float32);hnb=((b==0)|(b==2)).astype(np.float32)
    hn=hna.T@hnb
    hs=sum((a==g).astype(np.float32).T@(b==g).astype(np.float32) for g in [0,2])
    hc=np.divide(hs,hn,out=np.zeros_like(hs),where=hn>0)
    nearest=[];hits=[];hits_by_library=defaultdict(list)
    for i,sid in enumerate(source_ids):
        best=np.argsort(np.where(n[i]>=500,concord[i],-1))[-2:][::-1]
        for rank,j in enumerate(best,1):
            m=pair_metrics(source[:,i],target[:,j]);nearest.append(dict(source_library=sid,target_id=target_ids[j],rank=rank,**m))
        js=np.where((n[i]>=500)&((concord[i]>=0.95)|((hn[i]>=500)&(hc[i]>=0.99))))[0]
        for j in js:
            m=pair_metrics(source[:,i],target[:,j])
            if m['n_chromosomes']>=5:
                row=dict(source_library=sid,target_id=target_ids[j],**m);hits.append(row);hits_by_library[sid].append(row)
    write_csv(out/'nearest_goodman_matches.csv',nearest,['source_library','target_id','rank']+metrics)
    write_csv(out/'cross_panel_candidate_matches.csv',hits,['source_library','target_id']+metrics)
    # Candidate aliases: compare the unresolved dense labels to independently labeled GBS columns.
    alias_rows=[]
    for target_name,alias in [('282set_ILLHy','HY'),('282set_i1677a','IL677A'),('282set_Yu796','YU796_NS')]:
        for sid in source_ids:
            if sid.rsplit(':',1)[0].upper()==alias:
                alias_rows.append(dict(target_id=target_name,public_gbs_id=sid,proposed_phenotype_name=alias,**pair_metrics(source[:,source_index[sid]],target[:,target_index[target_name]])))
    write_csv(out/'unresolved_alias_concordance.csv',alias_rows,['target_id','public_gbs_id','proposed_phenotype_name']+metrics)
    decisions=[]
    for name,rows in groups.items():
        flags=[h for r in rows for h in hits_by_library[r['vcf_sample_id']]]
        if rows[0]['status']!='candidate_source':decision='exclude_metadata_overlap'
        elif any(h['screen']=='high_concordance_candidate' for h in flags):decision='exclude_high_concordance_target_candidate'
        elif flags:decision='hold_possible_target_match'
        elif name not in representatives:decision='hold_library_QC'
        else:decision='provisional_source_pass'
        decisions.append(dict(ames_name=name,metadata_status=rows[0]['status'],library_status=group_status[name],decision=decision,
                              representative_library=representatives.get(name,''),
                              representative_rule='highest_fingerprint_call_count_after_replicate_checks',
                              target_candidates='|'.join(sorted({h['target_id'] for h in flags}))))
    write_csv(out/'source_identity_decisions.csv',decisions,list(decisions[0]))
    report=dict(output_dir=str(out),source_libraries=len(source_ids),target_samples=len(target_ids),
                parameters=dict(spacing_bp=args.spacing_bp,min_source_call_rate=args.min_call_rate,min_source_maf=args.min_maf,
                                minimum_joint_calls=500,minimum_chromosomes=5,high_concordance=0.98,possible_concordance=0.95,possible_homozygous_concordance=0.99),
                marker_qc=dict(qc),replicate_status=dict(Counter(group_status.values())),
                source_decisions=dict(Counter(r['decision'] for r in decisions)),
                limitations=['Fingerprint screening thresholds are operational, not validated biological identity cutoffs.',
                             'Missing calls are excluded, never imputed. Only diploid 0/0, 0/1, 1/1 GT calls are used.',
                             'Exact coordinates and identical/reversed biallelic alleles only; no strand flips or ambiguous A/T,C/G sites.',
                             'High concordance can reflect close relatedness or sublines; candidate matches need review.',
                             'Low concordance across platforms can reflect calling differences, not just identity errors.',
                             'No libraries merged, no genotypes deleted, no phenotype labels changed, no models fitted.',
                             'Fingerprint call rates are not whole-genome call rates. Final cohort remains provisional.'])
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':main()
