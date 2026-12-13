"""Compare observed AtPoly/1001 genotypes in shared FT10 accessions.
Diagnostic only: no imputation, phenotype fitting, allele flips or sample relabeling.
Requires Python and NumPy. Large inputs and reports remain outside Git.
"""
import argparse
import csv
import json
import shutil
import tarfile
from datetime import datetime
from pathlib import Path
import numpy as np

BASE=Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data'


def read_csv(path):
    with path.open() as f: yield from csv.DictReader(f)


def write_csv(path, rows, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)


def ratio(a,b):
    return float(a/b) if b else None


def compare(x,y,axis):
    valid=(x>=0)&(y>=0)
    n=valid.sum(axis=axis)
    same=((x==y)&valid).sum(axis=axis)
    swapped=((2-x==y)&valid).sum(axis=axis)
    return n,same,swapped


def all_pairs(x,y):
    """Counts only jointly called sites; rows=AtPoly, columns=1001."""
    n=(x>=0).astype(np.int32) @ (y>=0).astype(np.int32).T
    same=np.zeros_like(n)
    for dosage in (0,1,2):
        same+=(x==dosage).astype(np.int32) @ (y==dosage).astype(np.int32).T
    return n,same


def run(a):
    audit=a.audit.resolve();summary=json.loads((audit/'summary.json').read_text())
    archive=Path(summary['source_archive']);data=Path(summary['reference_directory'])
    targets={r['sample'] for r in read_csv(audit/'target_FT10.csv')}
    fam=[line.split() for line in (data/'arabidopsis_1001.fam').read_text().splitlines()]
    ref_ids=[r[1] for r in fam]
    if len(set(ref_ids))!=len(ref_ids):raise ValueError('Duplicate FAM IDs')
    ids=sorted(targets & set(ref_ids));sample_rows=np.array([ref_ids.index(s) for s in ids])
    if len(ids)<2:raise ValueError('Need at least two shared accessions')
    candidates=[r for r in read_csv(audit/'marker_compatibility.csv')
        if r['status'] in ('direct_candidate','strand_ambiguous')]
    candidates.sort(key=lambda r:(int(r['chromosome']),int(r['position'])))
    if not candidates:raise ValueError('No candidate markers')
    keys=[r['reference_marker'] for r in candidates]
    if len(set(keys))!=len(keys):raise ValueError('Duplicate reference marker IDs in audit')
    lookup={k:i for i,k in enumerate(keys)}
    marker_count=len(candidates);bed_columns=np.full(marker_count,-1,dtype=np.int64)
    print(f'Comparing {len(ids)} shared accessions at {marker_count} candidate markers.',flush=True)
    with (data/'arabidopsis_1001.bim').open() as f:
        total_markers=0
        for j,line in enumerate(f):
            c,name,cm,pos,a1,a2=line.split();total_markers+=1
            if name not in lookup:continue
            k=lookup[name];r=candidates[k]
            if bed_columns[k]>=0:raise ValueError('Duplicate BIM marker')
            if (c,int(pos),a1,a2)!=(r['chromosome'],int(r['position']),r['reference_A1'],r['reference_A2']):
                raise ValueError('Audit/BIM mismatch: '+name)
            bed_columns[k]=j
    if np.any(bed_columns<0):raise ValueError('Audited markers missing from BIM')
    stride=(len(fam)+3)//4
    if (data/'arabidopsis_1001.bed').stat().st_size!=3+stride*total_markers:raise ValueError('BED dimensions disagree')
    y=np.full((len(ids),marker_count),-1,dtype=np.int8)
    decode=np.array([2,-1,1,0],dtype=np.int8)
    with (data/'arabidopsis_1001.bed').open('rb') as f:
        if f.read(3)!=bytes([108,27,1]):raise ValueError('Expected SNP-major BED')
        for k,j in enumerate(bed_columns):
            f.seek(3+int(j)*stride);raw=f.read(stride)
            if len(raw)!=stride:raise ValueError('Truncated BED')
            code=(np.frombuffer(raw,dtype=np.uint8)[sample_rows//4] >> (2*(sample_rows%4))) & 3
            y[:,k]=decode[code]
    x=np.full_like(y,-1);sample_index={s:i for i,s in enumerate(ids)}
    with tarfile.open(archive,'r:gz') as tar:
        def member(name):
            matches=[m for m in tar.getmembers() if Path(m.name).name==name and m.isfile()]
            if len(matches)!=1:raise ValueError('Expected one '+name)
            return matches[0]
        target_map=[line.decode().split() for line in tar.extractfile(member('genotype.map'))]
        target_index={r[1]:j for j,r in enumerate(target_map)}
        if len(target_index)!=len(target_map):raise ValueError('Duplicate MAP marker ID')
        target_columns=[]
        for r in candidates:
            j=target_index[r['target_marker']];m=target_map[j]
            if (m[0].lower().removeprefix('chr'),int(m[3]))!=(r['chromosome'],int(r['position'])):
                raise ValueError('Audit/MAP mismatch')
            target_columns.append(j)
        a1=np.array([r['reference_A1'] for r in candidates]);a2=np.array([r['reference_A2'] for r in candidates])
        target_columns=np.array(target_columns)*2
        seen=set()
        print('Reading shared-accession calls from AtPoly archive...',flush=True)
        for line in tar.extractfile(member('genotype.ped')):
            prefix=line.decode().split(maxsplit=6);sid=prefix[1]
            if sid in seen:raise ValueError('Duplicate PED accession')
            seen.add(sid)
            if sid not in sample_index:continue
            calls=prefix[6].split()
            if len(calls)!=2*len(target_map):raise ValueError('Malformed PED')
            if any(len(v)!=1 or v not in 'ACGT0' for v in calls):raise ValueError('Unsupported PED allele')
            calls=np.array(calls,dtype='U1');left=calls[target_columns];right=calls[target_columns+1]
            missing=(left=='0')|(right=='0')
            compatible=((left==a1)|(left==a2))&((right==a1)|(right==a2))
            dosage=(left==a1).astype(np.int8)+(right==a1).astype(np.int8)
            dosage[~compatible]=-2;dosage[missing]=-1
            x[sample_index[sid]]=dosage
        if set(ids)-seen:raise ValueError('Shared accession missing from PED')
    out=(a.output or audit.parent/('cross-platform-concordance-'+datetime.now().strftime('%Y%m%d-%H%M%S'))).resolve()
    out.mkdir(parents=True,exist_ok=False);shutil.copy2(__file__,out/Path(__file__).name)
    n,same,swapped=compare(x,y,axis=0)
    fields=['chromosome','position','target_marker','reference_marker','status','reference_A1','reference_A2',
        'paired_calls','matches','concordance','swapped_matches','swapped_concordance','swap_has_more_matches',
        'target_missing','target_incompatible','reference_missing','below_diagnostic_threshold']
    marker_rows=[]
    for k,r in enumerate(candidates):
        rate=ratio(same[k],n[k])
        marker_rows.append(dict(**{f:r[f] for f in fields[:7]},paired_calls=int(n[k]),matches=int(same[k]),
            concordance=rate,swapped_matches=int(swapped[k]),swapped_concordance=ratio(swapped[k],n[k]),
            swap_has_more_matches=bool(swapped[k]>same[k]),target_missing=int((x[:,k]==-1).sum()),
            target_incompatible=int((x[:,k]==-2).sum()),reference_missing=int((y[:,k]<0).sum()),
            below_diagnostic_threshold=rate is not None and rate<a.threshold))
    write_csv(out/'per_marker.csv',marker_rows,fields)
    direct=np.array([r['status']=='direct_candidate' for r in candidates])
    sample_rows_out=[];groups={}
    for label,mask in [('direct_candidate',direct),('strand_ambiguous',~direct)]:
        ns,ss,fs=compare(x[:,mask],y[:,mask],axis=1)
        for i,sid in enumerate(ids):
            sample_rows_out.append(dict(sample=sid,marker_group=label,paired_calls=int(ns[i]),
                matches=int(ss[i]),concordance=ratio(ss[i],ns[i])))
        gt=CounterPair(x[:,mask],y[:,mask])
        groups[label]=dict(markers=int(mask.sum()),paired_calls=int(ns.sum()),matches=int(ss.sum()),
            concordance=ratio(ss.sum(),ns.sum()),markers_below_threshold=sum(
                r['below_diagnostic_threshold'] for r in marker_rows if r['status']==label),genotype_pair_counts=gt)
    write_csv(out/'per_accession.csv',sample_rows_out,['sample','marker_group','paired_calls','matches','concordance'])
    # Identity diagnostic uses variable sites to avoid domination by common homozygotes.
    # This is only a search among the shared IDs, not all accessions or an alias proof.
    observed=(y>=0).sum(axis=0)
    af=np.divide(np.where(y>=0,y,0).sum(axis=0),2*observed,out=np.zeros(marker_count),where=observed>0)
    variable=np.flatnonzero(direct & (af>=.05) & (af<=.95) & (observed>=len(ids)*.95))
    selected=variable[np.round(np.linspace(0,len(variable)-1,min(a.identity_sites,len(variable)))).astype(int)] if len(variable) else variable
    if len(selected)<20:raise ValueError('Insufficient variable direct sites for identity diagnostic; marker reports saved')
    pn,ps=all_pairs(x[:,selected],y[:,selected])
    minimum=max(20,int(.9*len(selected)))
    rates=np.divide(ps,pn,out=np.full(ps.shape,np.nan),where=pn>=minimum)
    pairrows=[dict(atpoly_sample=ids[i],reference_sample=ids[j],paired_calls=int(pn[i,j]),
        concordance=float(rates[i,j]) if np.isfinite(rates[i,j]) else None) for i in range(len(ids)) for j in range(len(ids))]
    write_csv(out/'identity_pairwise.csv',pairrows,['atpoly_sample','reference_sample','paired_calls','concordance'])
    identity=[]
    for i,sid in enumerate(ids):
        finite=np.isfinite(rates[i]);best=float(np.nanmax(rates[i])) if finite.any() else None
        winners=[ids[j] for j in np.flatnonzero(finite & np.isclose(rates[i],best,rtol=0,atol=1e-12))] if best is not None else []
        own=float(rates[i,i]) if np.isfinite(rates[i,i]) else None
        identity.append(dict(sample=sid,same_id_concordance=own,best_concordance=best,
            best_reference_ids=';'.join(winners),number_tied_best=len(winners),
            another_id_strictly_better=best is not None and own is not None and best>own+1e-12))
    write_csv(out/'identity_diagnostics.csv',identity,list(identity[0]))
    write_csv(out/'identity_markers.csv',[dict(marker=candidates[k]['reference_marker']) for k in selected],['marker'])
    result=dict(shared_accessions=len(ids),candidate_markers=marker_count,groups=groups,
        diagnostic_threshold=a.threshold,identity_marker_count=len(selected),
        accessions_with_another_id_strictly_better=sum(r['another_id_strictly_better'] for r in identity),
        output_dir=str(out),limitations=[
            'Diagnostic only: no automatic allele flips, marker removal, or accession relabeling.',
            'Swap scores are hypotheses; rare variation, genotyping errors and heterozygosity can affect them.',
            'Strand-ambiguous markers are reported separately, not approved as anchors.',
            'Identity comparisons search shared IDs only and may tie for closely related lines.',
            'This checks supplied genotype files, not independent sequence truth or upstream imputation history.',
            'Phenotype prediction reference must continue to exclude all target accessions.'])
    (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    files=[archive,data/'arabidopsis_1001.bed',data/'arabidopsis_1001.bim',data/'arabidopsis_1001.fam',audit/'marker_compatibility.csv']
    (out/'input_files.json').write_text(json.dumps([dict(path=str(p.resolve()),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in files],indent=2)+'\n')
    print(json.dumps(result,indent=2))
    return result


def CounterPair(x,y):
    return {f'atpoly_{i}_reference_{j}':int(((x==i)&(y==j)).sum()) for i in (0,1,2) for j in (0,1,2)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',type=Path,default=BASE/'imputation-audit-20261209-160253')
    p.add_argument('--output',type=Path)
    p.add_argument('--threshold',type=float,default=.99,help='Diagnostic flag only; no filtering')
    p.add_argument('--identity-sites',type=int,default=5000)
    a=p.parse_args()
    if not 0<a.threshold<=1 or a.identity_sites<20:p.error('Invalid diagnostic controls')
    run(a)


if __name__=='__main__':main()
