"""Five-chromosome AtPoly imputation with restartable chromosome jobs.
Exports a fixed-size genome-wide prediction panel after genotype-quality filtering.
No phenotype training. Existing regional inputs are not overwritten.
"""
import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import arabidopsis_atpoly_impute as actual
from arabidopsis_imputation_pilot import BASE, read_csv, table


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def records(path):
    with gzip.open(path,'rt') as f:
        ids=None
        for line in f:
            if line.startswith('##'):continue
            r=line.rstrip().split('\t')
            if r[0]=='#CHROM':ids=r[9:];continue
            if ids is None:raise ValueError('Missing VCF header')
            yield ids,r


def quality(r,anchors,min_dr2):
    info=dict(v.split('=',1) for v in r[7].split(';') if '=' in v)
    value=info.get('DR2','.')
    dr2=float(value) if value!='.' else None
    if dr2 is not None and not np.isfinite(dr2):dr2=None
    anchor=(r[0],r[1],r[2],r[3],r[4]) in anchors
    return anchor or (dr2 is not None and dr2>=min_dr2),anchor,dr2


def spaced_indices(n,k):
    if k<1 or n<k:raise ValueError('Insufficient quality-passing markers for requested cap')
    return set(np.round(np.linspace(0,n-1,k)).astype(int).tolist())


def aggregate(root,cap,min_dr2):
    parts=[root/f'chr{c}' for c in range(1,6)]
    panels=[];expected_samples=None;total=0;report=[]
    for part in parts:
        roles=list(read_csv(part/'samples.csv'))
        if expected_samples is None:expected_samples=roles
        elif roles!=expected_samples:raise ValueError('Sample membership differs between chromosomes')
        anchors={(r['chromosome'],r['position'],r['reference_marker'],r['reference_A2'],r['reference_A1'])
            for r in read_csv(part/'anchors_used.csv')}
        target=[r['sample'] for r in roles if r['role']=='target']
        passed=n=0;last=0
        for ids,r in records(part/'imputed.vcf.gz'):
            if ids!=target:raise ValueError('VCF target sample order mismatch')
            if r[0]!=part.name[3:] or int(r[1])<=last:raise ValueError('Unsorted or duplicate VCF positions')
            last=int(r[1]);n+=1;passed+=quality(r,anchors,min_dr2)[0]
        setting=json.loads((part/'settings.json').read_text())
        if n!=setting['reference_variants']:raise ValueError('Imputation output count differs from reference')
        report.append(dict(chromosome=part.name[3:],output_variants=n,quality_pass=passed))
        panels.append((part,anchors));total+=passed
    table(root/'chromosome_summary.csv',report,list(report[0]))
    counts=dict(output_variants=sum(r['output_variants'] for r in report),quality_passing_variants=total,
        min_dr2=min_dr2,note='All chromosome imputation VCFs retained. No SNP cap applied to imputation.')
    (root/'genomewide_counts.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(json.dumps(counts,indent=2),flush=True)
    if cap==0:
        print('Counts ready. No prediction subset exported and no phenotype models fitted.',flush=True)
        return
    if cap==-1:cap=total
    selected=spaced_indices(total,cap)
    output=root/'prediction_panel'
    if output.exists():
        raise ValueError('Prediction panel already exists; do not silently overwrite it')
    output.mkdir()
    ids=[r['sample'] for r in expected_samples if r['role']=='target']
    dosage=np.empty((len(ids),cap),dtype=np.float32);meta=[];qual=[];rank=k=0
    for part,anchors in panels:
        source_af={r['marker']:r['reference_af'] for r in read_csv(part/'variants.csv')}
        for _,r in records(part/'imputed.vcf.gz'):
            passed,anchor,dr2=quality(r,anchors,min_dr2)
            if not passed:continue
            choose=rank in selected;rank+=1
            if not choose:continue
            fmt=r[8].split(':')
            if 'DS' not in fmt:raise ValueError('Missing DS')
            ds=np.array([float(v.split(':')[fmt.index('DS')]) for v in r[9:]])
            if not np.all(np.isfinite(ds)) or np.any((ds<0)|(ds>2)):raise ValueError('Invalid dosage')
            dosage[:,k]=ds;k+=1
            row=dict(chromosome=r[0],position=int(r[1]),marker=r[2],ref=r[3],alt=r[4],reference_af=source_af[r[2]],is_anchor=anchor)
            meta.append(row);qual.append(dict(**row,beagle_estimated_dr2=dr2))
    if k!=cap or len({r['marker'] for r in meta})!=cap:raise ValueError('Panel size/uniqueness failure')
    if {r['chromosome'] for r in meta}!={'1','2','3','4','5'}:raise ValueError('Selected panel does not span all five chromosomes')
    table(output/'variants.csv',meta,list(meta[0]));table(output/'variant_quality.csv',qual,list(qual[0]))
    table(output/'samples.csv',expected_samples,['sample','role'])
    np.savez_compressed(output/'imputed_dosages.npz',dosage=dosage,samples=np.array(ids),markers=np.array([r['marker'] for r in meta]))
    for row in report:row['selected_prediction_markers']=sum(m['chromosome']==row['chromosome'] for m in meta)
    table(root/'chromosome_summary.csv',report,list(report[0]))
    setting=json.loads((parts[0]/'settings.json').read_text())
    setting.update(scope='Genome-wide',chromosome='1-5',start=1,end=None,
        coverage_note=f'{cap} quality-passing markers across all five chromosomes; {total} eligible before optional sampling.',
        marker_cap=cap,selected_variants=cap,quality_passing_pool=total,min_dr2=min_dr2,
        selection='Even spacing over sorted quality-passing SNP indices, independent of phenotype values; no LD pruning.',
        genomewide_root=str(root))
    (output/'settings.json').write_text(json.dumps(setting,indent=2)+'\n')
    shutil.copy2(parts[0]/'input_files.json',output/'input_files.json')
    (output/'chromosome_vcf_checksums.json').write_text(json.dumps([
        dict(file=str(part/'imputed.vcf.gz'),sha256=digest(part/'imputed.vcf.gz')) for part in parts],indent=2)+'\n')
    (root/'complete.json').write_text(json.dumps(dict(prediction_panel=str(output),quality_passing_pool=total,selected_variants=cap),indent=2)+'\n')
    print('Genome-wide prediction inputs:',output,flush=True)
    print(json.dumps(report,indent=2))


def worker(a):
    part=a.output/f'chr{a.worker}'
    config=json.loads((a.output/'run_config.json').read_text())
    if not (part/'prepared.json').exists():
        if part.exists():part.rename(part.with_name(part.name+'-incomplete-'+datetime.now().strftime('%Y%m%d-%H%M%S')))
        cfg=SimpleNamespace(filtered=a.filtered,chromosome=a.worker,start=1,end=config['chromosome_ends'][a.worker])
        actual.prepare(cfg,part)
        (part/'prepared.json').write_text('{}\n')
    actual.run_beagle(a,part)
    (part/'complete.json').write_text('{}\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--filtered',type=Path,default=BASE/'imputation-filtered-anchors-20261209-213910')
    p.add_argument('--output',type=Path,default=BASE/'atpoly-genomewide-imputation')
    p.add_argument('--jar',type=Path,default=Path.home()/'Documents/software/beagle/beagle.27Feb25.75f.jar')
    p.add_argument('--java',default='/opt/homebrew/opt/openjdk/bin/java')
    p.add_argument('--threads',type=int,default=2);p.add_argument('--memory-gb',type=int,default=12)
    p.add_argument('--markers',type=int,default=0,help='0: report counts only (default); -1: export all quality-passing SNPs; positive: optional model-panel size');p.add_argument('--min-dr2',type=float,default=.8)
    p.add_argument('--worker',choices=list('12345'),help=argparse.SUPPRESS)
    a=p.parse_args();a.output=a.output.resolve();a.filtered=a.filtered.resolve();a.jar=a.jar.resolve()
    if a.threads<1 or a.memory_gb<1 or (a.markers not in (0,-1) and a.markers<5) or not 0<=a.min_dr2<=1:p.error('Invalid controls')
    if not a.jar.is_file() or not shutil.which(a.java):p.error('Java or Beagle JAR missing')
    if a.worker:worker(a);return
    old=json.loads((a.filtered/'settings.json').read_text());audit=Path(old['audit'])
    data=Path(json.loads((audit/'summary.json').read_text())['reference_directory'])
    ends={}
    with (data/'arabidopsis_1001.bim').open() as f:
        for line in f:
            c,_,_,pos,_,_=line.split()
            if c in set('12345'):ends[c]=max(ends.get(c,0),int(pos))
    if set(ends)!=set('12345'):raise ValueError('Expected five nuclear chromosomes')
    config=dict(filtered=str(a.filtered),jar_sha256=digest(a.jar),chromosome_ends=ends,
        threads=a.threads,memory_gb=a.memory_gb,min_dr2=a.min_dr2,
        anchor_sha256=digest(a.filtered/'accepted_anchors_genomewide.csv'),
        sources=[dict(path=str(data/f'arabidopsis_1001.{ext}'),bytes=(data/f'arabidopsis_1001.{ext}').stat().st_size,
            mtime_ns=(data/f'arabidopsis_1001.{ext}').stat().st_mtime_ns) for ext in ('bed','bim','fam')],
        code_sha256={Path(f).name:digest(Path(f)) for f in (__file__,actual.__file__,actual.pilot.__file__)})
    a.output.mkdir(parents=True,exist_ok=True);config_path=a.output/'run_config.json'
    if config_path.exists():
        if json.loads(config_path.read_text())!=config:raise ValueError('Settings/inputs/code changed; choose a new --output directory')
    else:config_path.write_text(json.dumps(config,indent=2)+'\n')
    if (a.output/'complete.json').exists():
        done=json.loads((a.output/'complete.json').read_text())
        if a.markers not in (0,done['selected_variants']) and not (a.markers==-1 and done['selected_variants']==done['quality_passing_pool']):
            raise ValueError('A different prediction panel already exists; use it or archive prediction_panel and complete.json before exporting another size')
        print(json.dumps(done,indent=2));return
    print('Genome-wide run:',a.output,flush=True)
    for c in '12345':
        part=a.output/f'chr{c}'
        if (part/'complete.json').exists():print('Reusing completed chromosome',c,flush=True);continue
        print('Processing chromosome',c,flush=True)
        cmd=[sys.executable,str(Path(__file__).resolve()),'--worker',c,'--output',str(a.output),
            '--filtered',str(a.filtered),'--jar',str(a.jar),'--java',a.java,'--threads',str(a.threads),'--memory-gb',str(a.memory_gb)]
        subprocess.run(cmd,check=True)
    if (a.output/'prediction_panel').exists():
        (a.output/'prediction_panel').rename(a.output/('prediction_panel-incomplete-'+datetime.now().strftime('%Y%m%d-%H%M%S')))
    aggregate(a.output,a.markers,a.min_dr2)


if __name__=='__main__':main()
