"""Impute actual AtPoly FT10 accessions in the validated pilot region.
No phenotype models or accuracy claims. Rebuilds reference excluding all target IDs.
Requires NumPy, Java and the same Beagle JAR used in the pilot.
"""
import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import tarfile
from collections import Counter
from datetime import datetime
from pathlib import Path
import numpy as np
import arabidopsis_imputation_pilot as pilot

BASE=pilot.BASE


def encode_pair(left,right,a1,a2):
    if left=='0' or right=='0':return -1
    if left not in (a1,a2) or right not in (a1,a2):
        raise ValueError(f'Incompatible observed alleles {left}/{right}; expected {a1}/{a2}')
    return int(left==a1)+int(right==a1)


def prepare(a,out):
    old=json.loads((a.filtered/'settings.json').read_text())
    audit=Path(old['audit']);info=json.loads((audit/'summary.json').read_text())
    data=Path(info['reference_directory']);archive=Path(info['source_archive'])
    target_rows=list(pilot.read_csv(audit/'target_FT10.csv'))
    targets=sorted(r['sample'] for r in target_rows)
    if len(set(targets))!=len(targets):raise ValueError('Duplicate target IDs')
    fam=[r.split() for r in (data/'arabidopsis_1001.fam').read_text().splitlines()]
    ids=[r[1] for r in fam]
    if len(set(ids))!=len(ids):raise ValueError('Duplicate reference IDs')
    reference=sorted(set(ids)-set(targets));ri=np.array([ids.index(s) for s in reference])
    if len(reference)<10:raise ValueError('Insufficient reference samples')
    chromosome=getattr(a,'chromosome',None) or old['chromosome']
    start=getattr(a,'start',None) or old['start'];end=getattr(a,'end',None) or old['end']
    anchors={}
    for r in pilot.read_csv(a.filtered/'accepted_anchors_genomewide.csv'):
        if r['status']!='direct_candidate' or int(r['paired_calls'])<=0 or int(r['matches'])/int(r['paired_calls'])<old['anchor_concordance_threshold']:
            raise ValueError('Invalid filtered anchor manifest')
        if r['chromosome']==chromosome and start<=int(r['position'])<=end:
            key=(int(r['position']),r['reference_marker'])
            if key in anchors:raise ValueError('Duplicate anchor')
            anchors[key]=r
    variants=[];positions=Counter();total=0
    with (data/'arabidopsis_1001.bim').open() as f:
        for j,line in enumerate(f):
            c,name,cm,pos,a1,a2=line.split();pos=int(pos);total+=1
            if c==chromosome and start<=pos<=end:
                variants.append((j,pos,name,a1,a2));positions[pos]+=1
    variants.sort(key=lambda r:r[1]);stride=(len(ids)+3)//4
    if (data/'arabidopsis_1001.bed').stat().st_size!=3+stride*total:raise ValueError('BED dimensions disagree')
    out.mkdir(parents=True,exist_ok=False)
    gt=np.array(['0/0','0/1','1/1','./.']);decode=np.array([2,-1,1,0],dtype=np.int8)
    kept=[];used=[];qc=Counter()
    with (data/'arabidopsis_1001.bed').open('rb') as bed,(out/'reference.unphased.vcf').open('w') as f:
        if bed.read(3)!=bytes([108,27,1]):raise ValueError('Expected SNP-major BED')
        pilot.header(f,reference,chromosome,end)
        for j,pos,name,a1,a2 in variants:
            if positions[pos]!=1 or len({a1,a2})!=2 or not {a1,a2}<=set('ACGT'):
                qc['duplicate_or_unsupported']+=1;continue
            bed.seek(3+j*stride);raw=bed.read(stride)
            if len(raw)!=stride:raise ValueError('Truncated BED')
            z=decode[(np.frombuffer(raw,dtype=np.uint8)[ri//4]>>(2*(ri%4)))&3]
            observed=z[z>=0]
            if not len(observed) or 1-len(observed)/len(z)>old['max_missing']:
                qc['missingness']+=1;continue
            af=float(observed.mean()/2)
            if min(af,1-af)<old['maf']:qc['maf']+=1;continue
            anchor=anchors.get((pos,name))
            if anchor and (anchor['reference_A1'],anchor['reference_A2'])!=(a1,a2):
                raise ValueError('Anchor/BIM allele mismatch')
            kept.append(dict(chromosome=chromosome,position=pos,marker=name,ref=a2,alt=a1,
                reference_af=af,is_anchor=bool(anchor)))
            if anchor:used.append(anchor)
            f.write(f'{chromosome}\t{pos}\t{name}\t{a2}\t{a1}\t.\tPASS\tPR\tGT\t'+'\t'.join(gt[z])+'\n')
    if len(used)<20:raise ValueError('Too few usable regional anchors')
    print(f'Reference prepared: {len(reference)} accessions, {len(kept)} variants. Reading actual AtPoly genotypes...',flush=True)
    x=np.full((len(targets),len(used)),-1,dtype=np.int8);ti={s:i for i,s in enumerate(targets)}
    with tarfile.open(archive,'r:gz') as tar:
        def member(name):
            found=[m for m in tar.getmembers() if Path(m.name).name==name and m.isfile()]
            if len(found)!=1:raise ValueError('Expected one '+name)
            return found[0]
        mapping=[r.decode().split() for r in tar.extractfile(member('genotype.map'))]
        mi={r[1]:i for i,r in enumerate(mapping)}
        if len(mi)!=len(mapping):raise ValueError('Duplicate MAP marker')
        columns=[]
        for r in used:
            j=mi[r['target_marker']];m=mapping[j]
            if (m[0].lower().removeprefix('chr'),int(m[3]))!=(chromosome,int(r['position'])):
                raise ValueError('Target MAP coordinates disagree')
            columns.append(j)
        seen=set()
        for line in tar.extractfile(member('genotype.ped')):
            r=line.decode().split(maxsplit=6);sid=r[1]
            if sid in seen:raise ValueError('Duplicate PED ID')
            seen.add(sid)
            if sid not in ti:continue
            calls=r[6].split()
            if len(calls)!=2*len(mapping):raise ValueError('Malformed PED genotype row')
            for k,j in enumerate(columns):
                x[ti[sid],k]=encode_pair(calls[2*j],calls[2*j+1],used[k]['reference_A1'],used[k]['reference_A2'])
        if set(targets)-seen:raise ValueError('Target missing from PED')
    with (out/'target.observed.vcf').open('w') as f:
        pilot.header(f,targets,chromosome,end)
        for k,r in enumerate(used):
            f.write(f'{chromosome}\t{r["position"]}\t{r["reference_marker"]}\t{r["reference_A2"]}\t{r["reference_A1"]}\t.\tPASS\tPR\tGT\t'+'\t'.join(gt[x[:,k]])+'\n')
    pilot.table(out/'variants.csv',kept,list(kept[0]))
    pilot.table(out/'anchors_used.csv',used,list(used[0]))
    pilot.table(out/'samples.csv',[dict(sample=s,role='reference') for s in reference]+
        [dict(sample=s,role='target') for s in targets],['sample','role'])
    pilot.table(out/'target_call_qc.csv',[dict(sample=s,anchors=len(used),
        missing=int((x[i]<0).sum()),heterozygous=int((x[i]==1).sum())) for i,s in enumerate(targets)],
        ['sample','anchors','missing','heterozygous'])
    with (out/'pilot.map').open('w') as f:
        for pos in (start,end):f.write(f'{chromosome}\tpos{pos}\t{pos/1e6*old["cm_per_mb"]}\t{pos}\n')
    for path in (Path(__file__),Path(pilot.__file__)):shutil.copy2(path,out/path.name)
    config=dict(reference_samples=len(reference),target_samples=len(targets),
        excluded_shared_ids=len(set(ids)&set(targets)),chromosome=chromosome,start=start,end=end,
        reference_variants=len(kept),anchor_variants=len(used),target_missing_calls=int((x<0).sum()),
        ne=old['ne'],seed=old['seed'],cm_per_mb=old['cm_per_mb'],maf=old['maf'],max_missing=old['max_missing'],
        qc_removed=dict(qc),filtered_pilot=str(a.filtered.resolve()),
        limitations=['Imputation interval only; no phenotype prediction or empirical target accuracy.',
          'No observed truth for untyped target sites: Beagle DR2 is an estimate, not measured accuracy.',
          'Reference has 1000 rather than 900 samples, so reference QC counts may change.',
          'Uniform map and provisional REF labels retained from pilot; A1/A2 matched by nucleotide.',
          'Exact target IDs excluded; unresolved aliases and cross-platform call discrepancies remain.',
          'All 194 targets retained, including previously flagged accessions; no relabeling performed.'])
    (out/'settings.json').write_text(json.dumps(config,indent=2)+'\n')
    paths=[archive,data/'arabidopsis_1001.bed',data/'arabidopsis_1001.bim',data/'arabidopsis_1001.fam',a.filtered/'accepted_anchors_genomewide.csv']
    (out/'input_files.json').write_text(json.dumps([dict(path=str(p.resolve()),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in paths],indent=2)+'\n')
    print(json.dumps(config,indent=2),flush=True)


def run_beagle(a,out):
    settings=json.loads((out/'settings.json').read_text())
    digest=hashlib.sha256(a.jar.read_bytes()).hexdigest()
    previous=json.loads((a.filtered/'commands.json').read_text())
    if digest!=previous['sha256']:raise ValueError('Beagle JAR differs from validated pilot')
    common=[f'map={out/"pilot.map"}',f'ne={settings["ne"]}',f'seed={settings["seed"]}',f'nthreads={a.threads}']
    commands=[]
    for label,options in [('phase_reference',[f'gt={out/"reference.unphased.vcf"}',f'out={out/"reference.phased"}','impute=false']),
        ('impute_atpoly',[f'gt={out/"target.observed.vcf"}',f'ref={out/"reference.phased.vcf.gz"}',f'out={out/"imputed"}','impute=true','gp=true'])]:
        cmd=[shutil.which(a.java),f'-Xmx{a.memory_gb}g','-jar',str(a.jar.resolve())]+options+common
        commands.append(cmd);(out/'commands.json').write_text(json.dumps(dict(sha256=digest,commands=commands),indent=2)+'\n')
        print('Running',label,flush=True)
        with (out/(label+'.console.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)


def summarize(out):
    variants=list(pilot.read_csv(out/'variants.csv'))
    ids=[r['sample'] for r in pilot.read_csv(out/'samples.csv') if r['role']=='target']
    keys={(r['chromosome'],int(r['position']),r['ref'],r['alt']):i for i,r in enumerate(variants)}
    if len(keys)!=len(variants):raise ValueError('Duplicate variant key')
    dosage=np.full((len(ids),len(variants)),np.nan,dtype=np.float32);seen=set();quality=[]
    with gzip.open(out/'imputed.vcf.gz','rt') as f:
        order=None
        for line in f:
            if line.startswith('##'):continue
            r=line.rstrip().split('\t')
            if r[0]=='#CHROM':
                if len(r[9:])!=len(ids) or set(r[9:])!=set(ids):raise ValueError('Unexpected target samples')
                order=[r[9:].index(s) for s in ids];continue
            if order is None:raise ValueError('No sample header')
            key=(r[0],int(r[1]),r[3],r[4])
            if key not in keys:raise ValueError('Unexpected output variant')
            i=keys[key]
            if i in seen:raise ValueError('Duplicate output variant')
            seen.add(i);fmt=r[8].split(':')
            if 'DS' not in fmt:raise ValueError('Missing DS in Beagle output')
            values=np.array([float(r[9+j].split(':')[fmt.index('DS')]) for j in order])
            if not np.all(np.isfinite(values)) or np.any((values<0)|(values>2)):raise ValueError('Invalid dosage')
            dosage[:,i]=values
            info=dict(v.split('=',1) for v in r[7].split(';') if '=' in v)
            dr2=float(info['DR2']) if 'DR2' in info and info['DR2']!='.' else None
            if dr2 is not None and not np.isfinite(dr2):dr2=None
            quality.append(dict(**variants[i],beagle_estimated_dr2=dr2))
    if len(seen)!=len(variants):raise ValueError('Some reference sites missing from imputation output')
    # Column order is variants.csv order, regardless of VCF record order.
    np.savez_compressed(out/'imputed_dosages.npz',dosage=dosage,samples=np.array(ids),markers=np.array([r['marker'] for r in variants]))
    pilot.table(out/'variant_quality.csv',quality,list(quality[0]))
    untyped=[r for r in quality if r['is_anchor']=='False']
    dr2=[r['beagle_estimated_dr2'] for r in untyped if r['beagle_estimated_dr2'] is not None]
    result=dict(target_accessions=len(ids),output_variants=len(variants),observed_anchor_variants=len(variants)-len(untyped),
        imputed_untyped_variants=len(untyped),untyped_with_dr2=len(dr2),
        median_estimated_dr2=float(np.median(dr2)) if dr2 else None,
        untyped_estimated_dr2_ge_08=sum(v>=.8 for v in dr2),
        empirical_accuracy=None,note='DR2 is model-estimated quality, not measured target accuracy. No quality filtering applied.',
        output_dir=str(out))
    (out/'imputation_summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--filtered',type=Path,default=BASE/'imputation-filtered-anchors-20261209-213910')
    p.add_argument('--jar',type=Path,default=Path.home()/'Documents/software/beagle/beagle.27Feb25.75f.jar')
    p.add_argument('--java',default='/opt/homebrew/opt/openjdk/bin/java')
    p.add_argument('--threads',type=int,default=2);p.add_argument('--memory-gb',type=int,default=8)
    p.add_argument('--output',type=Path);p.add_argument('--prepare-only',action='store_true');p.add_argument('--summarize-only',action='store_true')
    a=p.parse_args()
    if a.summarize_only:
        if not a.output:p.error('--summarize-only requires --output')
        summarize(a.output.resolve());return
    if a.threads<1 or a.memory_gb<1:p.error('Positive threads and memory required')
    if not a.prepare_only and (not a.jar.is_file() or not shutil.which(a.java)):p.error('Beagle JAR or Java missing')
    out=(a.output or a.filtered.parent/('atpoly-regional-imputation-'+datetime.now().strftime('%Y%m%d-%H%M%S'))).resolve()
    print('Output directory:',out,flush=True);prepare(a,out)
    if not a.prepare_only:run_beagle(a,out);summarize(out)


if __name__=='__main__':main()
