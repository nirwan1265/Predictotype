"""Repeat the masked pilot with >=99% concordant, unambiguous anchors.
Reuses the original phased reference, samples and exact hidden scoring sites.
No phenotype fitting and no automatic allele flips. Requires NumPy, Java, Beagle.
"""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
from collections import Counter
from datetime import datetime
from pathlib import Path

import arabidopsis_imputation_pilot as pilot

BASE=pilot.BASE


def choose_anchors(rows,threshold=.99):
    result={}
    for r in rows:
        if r['status']!='direct_candidate':continue
        n=int(r['paired_calls']);matches=int(r['matches'])
        if not 0<=matches<=n:raise ValueError('Invalid concordance counts')
        if n<=0 or matches/n<threshold:continue
        key=(r['chromosome'],int(r['position']),r['reference_marker'])
        if key in result:raise ValueError('Duplicate anchor')
        result[key]=r
    if not result:raise ValueError('No anchors pass threshold')
    return result


def filter_target(source,destination,anchors,truth_keys):
    before=after=0;seen=set()
    with source.open() as f,destination.open('w') as out:
        for line in f:
            if line.startswith('#'):out.write(line);continue
            r=line.rstrip().split('\t');before+=1
            key=(r[0],int(r[1]),r[2])
            if key not in anchors:continue
            if key in seen:raise ValueError('Duplicate anchor in pilot VCF')
            seen.add(key);a=anchors[key]
            if (r[3],r[4])!=(a['reference_A2'],a['reference_A1']):
                raise ValueError('Concordance report and pilot alleles disagree')
            if (r[0],int(r[1]),r[3],r[4]) in truth_keys:raise ValueError('Hidden scoring site exposed as anchor')
            out.write(line);after+=1
    return before,after


def prepare(a,out):
    old=a.previous.resolve();concordance=a.concordance.resolve()
    settings=json.loads((old/'settings.json').read_text())
    group=json.loads((concordance/'summary.json').read_text())
    # This filter was calibrated on shared AtPoly accessions, disjoint from pilot reference/validation.
    shared={r['sample'] for r in pilot.read_csv(concordance/'per_accession.csv')}
    samples=list(pilot.read_csv(old/'samples.csv'))
    if shared & {r['sample'] for r in samples}:raise ValueError('Pilot samples overlap concordance calibration accessions')
    anchors=choose_anchors(pilot.read_csv(concordance/'per_marker.csv'),a.threshold)
    if any(int(r['paired_calls'])!=group['shared_accessions'] for r in anchors.values()):
        raise ValueError('Expected complete paired calls for this concordance-filtered comparison')
    out.mkdir(parents=True,exist_ok=False)
    for name in ('reference.phased.vcf.gz','pilot.map','samples.csv','hidden_truth.npz','hidden_sites.csv'):
        shutil.copy2(old/name,out/name)
    shutil.copy2(old/'accuracy_summary.json',out/'original_accuracy_summary.json')
    shutil.copy2(old/'per_variant_accuracy.csv',out/'original_per_variant_accuracy.csv')
    shutil.copy2(__file__,out/Path(__file__).name)
    shutil.copy2(pilot.__file__,out/Path(pilot.__file__).name)
    fields=list(next(iter(anchors.values())))
    pilot.table(out/'accepted_anchors_genomewide.csv',anchors.values(),fields)
    with (out/'accepted_anchor_ids.txt').open('w') as f:
        for r in anchors.values():f.write(r['reference_marker']+'\n')
    # Candidate-covered windows only; omitted windows must not be interpreted as covered.
    windows={};by_chr=Counter()
    for c,pos,name in anchors:
        by_chr[c]+=1;key=(c,(pos-1)//50000*50000+1)
        windows[key]=windows.get(key,0)+1
    pilot.table(out/'accepted_anchor_windows.csv',[
        dict(chromosome=c,start=start,end=start+49999,anchors=n)
        for (c,start),n in sorted(windows.items(),key=lambda x:(int(x[0][0]),x[0][1]))],
        ['chromosome','start','end','anchors'])
    truth=list(pilot.read_csv(out/'hidden_sites.csv'))
    keys={(r['chromosome'],int(r['position']),r['ref'],r['alt']) for r in truth}
    before,after=filter_target(old/'target.masked.vcf',out/'target.masked.vcf',anchors,keys)
    if before!=settings['anchor_variants'] or after<20:raise ValueError('Unexpected original count or too few retained anchors')
    settings.update(previous_pilot=str(old),concordance_report=str(concordance),
        anchor_concordance_threshold=a.threshold,genomewide_accepted_anchors=len(anchors),
        accepted_anchors_by_chromosome=dict(by_chr),original_anchor_variants=before,
        anchor_variants=after,removed_region_anchors=before-after,
        hidden_scoring_variants=len(truth),
        scoring_note='Exactly the original hidden sites. Dropped anchors are not added to evaluation.',
        reference_note='Original phased reference reused; no repeat reference phasing.',
        interpretation='Tests coverage loss from stricter anchors on 1001 pseudo-truth, not actual AtPoly imputation.')
    (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    files=[old/'reference.phased.vcf.gz',old/'target.masked.vcf',old/'hidden_truth.npz',old/'samples.csv',
        old/'hidden_sites.csv',old/'pilot.map',concordance/'per_marker.csv']
    (out/'input_checksums.json').write_text(json.dumps([
        dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in files],indent=2)+'\n')
    print(json.dumps(settings,indent=2),flush=True)


def run(a,out):
    original=json.loads((a.previous/'commands.json').read_text())
    jar=a.jar.resolve();digest=hashlib.sha256(jar.read_bytes()).hexdigest()
    if digest!=original['sha256']:raise ValueError('Use the same Beagle JAR as the original pilot')
    # Preserve original imputation options; replace only file locations and Java executable.
    original_command=original['commands'][-1]
    options=[v for v in original_command if '=' in v]
    replacements={key:str(out/name) for key,name in [('gt','target.masked.vcf'),
        ('ref','reference.phased.vcf.gz'),('out','imputed'),('map','pilot.map')]}
    opts=[v.split('=',1)[0]+'='+replacements[v.split('=',1)[0]]
        if v.split('=',1)[0] in replacements else v for v in options]
    cmd=[shutil.which(a.java),'-Xmx8g','-jar',str(jar)]+opts
    (out/'commands.json').write_text(json.dumps(dict(jar=str(jar),sha256=digest,commands=[cmd]),indent=2)+'\n')
    print('Running imputation with filtered anchors; reusing phased reference.',flush=True)
    with (out/'impute.console.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    pilot.score(out)
    compare(out)


def compare(out):
    old=json.loads((out/'original_accuracy_summary.json').read_text())
    new=json.loads((out/'accuracy_summary.json').read_text())
    if old['hidden_sites']!=new['hidden_sites'] or old['evaluable_genotypes']!=new['evaluable_genotypes']:
        raise ValueError('Evaluation denominators differ')
    rows=[]
    for metric in ('hard_call_concordance','minor_allele_carrier_concordance','dosage_rmse',
        'mean_per_site_dosage_r2','sites_with_defined_r2'):
        x,y=old[metric],new[metric]
        rows.append(dict(metric=metric,original_anchors=x,filtered_anchors=y,
            difference=y-x if x is not None and y is not None else None))
    pilot.table(out/'comparison.csv',rows,list(rows[0]))
    # r-squared may be undefined at different sites: also compare the common defined subset.
    def read_r2(path):
        return {(r['chromosome'],r['position'],r['ref'],r['alt']):float(r['dosage_r2'])
            for r in pilot.read_csv(path) if r['dosage_r2']!=''}
    x=read_r2(out/'original_per_variant_accuracy.csv');y=read_r2(out/'per_variant_accuracy.csv')
    common=x.keys() & y.keys()
    matched=dict(sites=len(common),original_mean_r2=sum(x[k] for k in common)/len(common) if common else None,
        filtered_mean_r2=sum(y[k] for k in common)/len(common) if common else None)
    (out/'matched_defined_r2.json').write_text(json.dumps(matched,indent=2)+'\n')
    print('Comparison on identical hidden sites:')
    print(json.dumps(rows,indent=2))
    print('Saved results to',out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous',type=Path,default=BASE/'imputation-pilot-20261209-162832')
    p.add_argument('--concordance',type=Path,default=BASE/'cross-platform-concordance-20261209-205555')
    p.add_argument('--jar',type=Path,default=Path.home()/'Documents/software/beagle/beagle.27Feb25.75f.jar')
    p.add_argument('--java',default='/opt/homebrew/opt/openjdk/bin/java')
    p.add_argument('--output',type=Path)
    p.add_argument('--threshold',type=float,default=.99)
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--score-only',action='store_true')
    a=p.parse_args()
    if a.score_only:
        if not a.output:p.error('--score-only requires --output')
        pilot.score(a.output);compare(a.output);return
    if not 0<a.threshold<=1:p.error('Threshold must be in (0,1]')
    if not a.prepare_only and (not a.jar.is_file() or not shutil.which(a.java)):
        p.error('Beagle JAR or Java missing; specify --jar and --java')
    out=(a.output or a.previous.parent/('imputation-filtered-anchors-'+datetime.now().strftime('%Y%m%d-%H%M%S'))).resolve()
    print('Output directory:',out,flush=True)
    prepare(a,out)
    if not a.prepare_only:run(a,out)


if __name__=='__main__':main()
