"""Prepare indexed inputs and run buffered imputation across ALL ten chromosomes.

Users execute explicitly. Does not train models, choose SNPs by phenotype or delete originals.
"""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import re
from datetime import datetime

# B73 AGPv4 chromosome lengths, not v5. Windows cover every base.
LENGTHS=[307041717,244442276,235667834,246994605,223902240,
         174033170,182381542,181122637,159769782,150982314]
BASE=Path.home()/'Documents/Research/data/Maize/Ames_Goodman'


def require_free_space(path, minimum_gb):
    free=shutil.disk_usage(path).free/1024**3
    if free<minimum_gb:
        raise RuntimeError(f'Only {free:.1f} GiB free; need at least {minimum_gb:g} GiB before another chunk. '
                           'Free space or move the workflow; completed outputs are preserved.')


def save_chunk_status(path, reports):
    """Replace the checkpoint only after its new contents reach disk."""
    temp=path.with_name(path.name+'.partial')
    try:
        with temp.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(reports[0]),lineterminator='\n')
            w.writeheader();w.writerows(reports);f.flush();os.fsync(f.fileno())
        os.replace(temp,path)
    except OSError:
        raise RuntimeError('Cannot save checkpoint; stopping. Existing checkpoint and completed chunk markers preserved.')


def disk_full_in_logs(folder):
    for path in folder.glob('*.console.log'):
        with path.open('rb') as f:
            f.seek(max(0,path.stat().st_size-65536))
            if b'No space left on device' in f.read():return True
    return False


def chunks(length, width=5000000, buffer=1000000):
    for start in range(1,length+1,width):
        end=min(length,start+width-1)
        # Expand short chromosome-end segments enough for regional validation.
        left=max(1,start-buffer);right=min(length,end+buffer)
        if right-left<=2*buffer:
            left=max(1,right-3*buffer)
        yield start,end,left,right


def call(cmd, **kwargs):
    print('Running:', ' '.join(map(str,cmd)),flush=True)
    subprocess.run(list(map(str,cmd)),check=True,**kwargs)


def stream_gt_subset(source, samples, destination, max_records=None):
    """Write a canonical GT-only VCF; never edit or reinterpret the input alleles.

    Legacy TASSEL SAMPLE metadata and unused INFO/FORMAT annotations are not
    needed by imputation. Selecting GT directly also avoids malformed PL headers.
    """
    if len(samples)!=len(set(samples)) or not samples:raise ValueError('Invalid sample list')
    process=None
    if source.suffix=='.zst':
        process=subprocess.Popen(['zstd','-dc',str(source)],stdout=subprocess.PIPE)
        stream=process.stdout
    else:stream=gzip.open(source,'rb') if source.suffix=='.gz' else source.open('rb')
    count=0;skipped=0;ix=None;previous=None;limited=False
    try:
        for line in stream:
            if line.startswith(b'##'):continue
            if line.startswith(b'#CHROM'):
                names=line.rstrip(b'\r\n').decode().split('\t')[9:]
                if len(names)!=len(set(names)):raise ValueError('Duplicate VCF sample IDs')
                lookup={name:i for i,name in enumerate(names)}
                missing=set(samples)-set(names)
                if missing:raise ValueError('Samples missing from VCF: '+str(sorted(missing)[:5]))
                ix=[lookup[s] for s in samples]
                destination.write(b'##fileformat=VCFv4.2\n##source=Predictotype_GT_only_legacy_header_adapter\n')
                for c,length in enumerate(LENGTHS,1):
                    destination.write(f'##contig=<ID={c},length={length}>\n'.encode())
                destination.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Original genotype call">\n')
                destination.write(('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(samples)+'\n').encode())
                continue
            if line.startswith(b'#'):continue
            if ix is None:raise ValueError('VCF sample header missing')
            fields=line.rstrip(b'\r\n').split(b'\t',9)
            if len(fields)!=10:raise ValueError('Malformed VCF record')
            chrom=fields[0].decode()
            if chrom not in {str(c) for c in range(1,11)}:
                skipped+=1;continue
            pos=int(fields[1]);loc=(int(chrom),pos)
            if not 1<=pos<=LENGTHS[int(chrom)-1]:raise ValueError('Position outside AGPv4 chromosome length')
            if previous is not None and loc<previous:raise ValueError('VCF records not coordinate sorted')
            previous=loc
            fmt=fields[8].split(b':')
            if b'GT' not in fmt:raise ValueError('GT field missing')
            gt_index=fmt.index(b'GT');cells=fields[9].split(b'\t')
            if len(cells)!=len(names):raise ValueError('VCF sample count mismatch')
            calls=[]
            for i in ix:
                cell=cells[i].split(b':')
                gt=cell[gt_index] if gt_index<len(cell) else b'.'
                if not re.fullmatch(rb'(\.|[0-9]+)([/|](\.|[0-9]+))*',gt):raise ValueError('Invalid GT call')
                calls.append(gt)
            # Only GT is consumed by downstream code. Preserve ID, REF, ALT and
            # GT exactly; remove unused QUAL/FILTER/INFO and likelihood fields.
            destination.write(b'\t'.join(fields[:5]+[b'.',b'.',b'.',b'GT']+calls)+b'\n')
            count+=1
            if max_records is not None and count>=max_records:
                limited=True;break
        if ix is None or count==0:raise ValueError('No nuclear genotype records found')
    finally:
        stream.close()
        if process:
            if limited or sys.exc_info()[0] is not None:process.terminate()
            rc=process.wait()
            if not limited and sys.exc_info()[0] is None and rc!=0:raise RuntimeError('zstd decompression failed')
    return dict(nuclear_records=count,non_nuclear_records_skipped=skipped,
                adaptation='GT-only: retain original sample IDs, alleles, positions and calls; discard unused metadata')


def archive_partial(paths):
    suffix='.incomplete-'+datetime.now().strftime('%Y%m%d-%H%M%S-%f')
    for path in paths:
        if path.exists():
            backup=path.with_name(path.name+suffix)
            path.rename(backup)
            print('Preserved incomplete output:',backup,flush=True)


def index_inputs(a):
    for tool in ('bcftools','zstd'):
        if not shutil.which(tool):raise ValueError('Missing '+tool)
    folder=a.output/'indexed';folder.mkdir(parents=True,exist_ok=True)
    # Retain only the already identity-screened samples; no phenotype selection.
    cohort=list(csv.DictReader((a.previous/'inputs/phenotypes.csv').open()))
    for role,label in [('source_train','ames'),('target_test','goodman')]:
        (folder/(label+'.samples')).write_text(''.join(r['sample']+'\n' for r in cohort if r['role']==role))
    jobs=[('ames',a.data/'ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz')]+[
        (f'goodman_chr{c}',a.data/'Goodman282_AGPv4'/f'hmp321_282_agpv4_chr{c}.vcf.zst') for c in range(1,11)]
    for label,source in jobs:
        target=folder/(label+'.bcf');marker=folder/(label+'.complete.json')
        identity=dict(source=str(source.resolve()),size=source.stat().st_size,mtime=source.stat().st_mtime_ns,
                      samples=(folder/('ames.samples' if label=='ames' else 'goodman.samples')).read_text())
        if marker.exists():
            if json.loads(marker.read_text())!=identity:raise ValueError('Inputs changed: use a new output directory')
            if target.is_file() and Path(str(target)+'.csi').is_file():continue
            raise ValueError('Incomplete index despite completion marker')
        partial=folder/(label+'.partial.bcf')
        archive_partial([target,Path(str(target)+'.csi'),partial,Path(str(partial)+'.csi')])
        samples=identity['samples'].splitlines()
        print('Building GT-only index:',label,flush=True)
        log=folder/(label+'.index.log')
        with log.open('w') as err:
            process=subprocess.Popen(['bcftools','view','-Ob','-o',str(partial),'-'],stdin=subprocess.PIPE,stderr=err)
            try:
                report=stream_gt_subset(source,samples,process.stdin)
                process.stdin.close()
                rc=process.wait()
                if rc:raise RuntimeError(f'bcftools failed ({rc}); see {log}')
            except BaseException:
                try:process.stdin.close()
                except BrokenPipeError:pass
                if process.poll() is None:process.terminate()
                process.wait()
                raise
        actual=subprocess.check_output(['bcftools','query','-l',str(partial)],text=True).splitlines()
        if actual!=samples:raise ValueError('Indexed sample order mismatch')
        call(['bcftools','index',partial])
        partial.rename(target);Path(str(partial)+'.csi').rename(Path(str(target)+'.csi'))
        (folder/(label+'.header_adapter.json')).write_text(json.dumps(report,indent=2)+'\n')
        marker.write_text(json.dumps(identity,indent=2)+'\n')


def plan(a):
    a.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for c,length in enumerate(LENGTHS,1):
        for start,end,left,right in chunks(length):
            rows.append(dict(chromosome=c,core_start=start,core_end=end,start=left,end=right,
                             directory=f'chr{c}_{start}_{end}'))
    with (a.output/'chunks.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    print(f'{len(rows)} buffered chunks covering chromosomes 1–10; no imputation run by plan.')
    return rows


def run(a):
    if not a.allow_target_reference:raise ValueError('Supply --allow-target-reference for this transductive design')
    for tool in ('bcftools','zstd',a.java):
        if not shutil.which(tool):raise ValueError('Missing executable: '+tool)
    if not a.jar.is_file():raise FileNotFoundError(a.jar)
    for label in ['ames']+[f'goodman_chr{c}' for c in range(1,11)]:
        p=a.output/'indexed'/(label+'.bcf')
        if not p.is_file() or not Path(str(p)+'.csi').is_file() or not (a.output/'indexed'/(label+'.complete.json')).is_file():
            raise FileNotFoundError('Run index first; missing indexed input: '+str(p))
    rows=plan(a);folder=a.output/'chunks';folder.mkdir(exist_ok=True)
    env=dict(os.environ,MAIZE_INDEXED_DIR=str((a.output/'indexed').resolve()))
    reports=[]
    for r in rows:
        out=folder/r['directory'];complete=out/'genomewide_chunk_complete.json'
        cmd=[sys.executable,'scripts/maize_imputation.py','ames','--allow-target-reference',
             '--data-dir',str(a.data),'--concordance',str(a.concordance),'--chromosome',str(r['chromosome']),
             '--start',str(r['start']),'--end',str(r['end']),'--output',str(out),
             '--jar',str(a.jar),'--java',a.java,'--threads',str(a.threads),'--memory-gb',str(a.memory_gb)]
        try:
            if complete.exists():
                if json.loads(complete.read_text())['command']!=cmd:raise ValueError('Completed chunk parameters changed')
            else:
                if out.exists():raise ValueError('Partial chunk exists: inspect it and move aside before retrying')
                require_free_space(a.output,a.min_free_gb)
                call(cmd,env=env)
                # Keep only the nonoverlapping core; retain buffered files for audit.
                dest=out/'core.imputed.vcf.gz'
                call(['bcftools','view','-t',f'{r["chromosome"]}:{r["core_start"]}-{r["core_end"]}',
                      '-Oz','-o',dest,out/'ames.imputed.vcf.gz'])
                call(['bcftools','index',dest])
                complete.write_text(json.dumps(dict(command=cmd),indent=2)+'\n')
            if not (out/'core.imputed.vcf.gz').is_file():raise ValueError('Completed core file missing')
            reports.append(dict(r,status='ok',error=''))
        except (ValueError,subprocess.CalledProcessError) as e:
            reports.append(dict(r,status='failed',error=str(e)))
            if disk_full_in_logs(out):
                raise RuntimeError('Disk exhaustion reported by Beagle; stopping immediately. Preserve outputs and free space before retrying.') from e
        save_chunk_status(a.output/'chunk_status.csv',reports)
    if any(r['status']!='ok' for r in reports):
        raise RuntimeError('Some chunks failed; no whole-genome completion claimed. Inspect chunk_status.csv.')
    (a.output/'core_vcfs.txt').write_text(''.join(str((folder/r['directory']/'core.imputed.vcf.gz').resolve())+'\n' for r in rows))
    print('All chunks completed. Review validation and DR2 by chromosome before LD pruning/model fitting. Core paths: core_vcfs.txt')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['plan','index','run'])
    p.add_argument('--output',type=Path,default=BASE/'maize-genomewide-imputation')
    p.add_argument('--data',type=Path,default=BASE)
    p.add_argument('--previous',type=Path,default=BASE/'maize-regional-transfer-15498c727032')
    p.add_argument('--concordance',type=Path,default=BASE/'concordance-20261211-094936')
    p.add_argument('--jar',type=Path,default=Path.home()/'Documents/software/beagle/beagle.27Feb25.75f.jar')
    p.add_argument('--java',default='/opt/homebrew/opt/openjdk/bin/java')
    p.add_argument('--threads',type=int,default=4);p.add_argument('--memory-gb',type=int,default=8)
    p.add_argument('--allow-target-reference',action='store_true')
    p.add_argument('--min-free-gb',type=float,default=50,
                   help='Minimum free GiB before each new chunk (default 50); not a total-run space estimate')
    a=p.parse_args()
    if a.threads<1 or a.memory_gb<1:p.error('Positive resource settings required')
    if not 0<a.min_free_gb<float('inf'):p.error('Positive finite --min-free-gb required')
    if a.action=='plan':plan(a)
    elif a.action=='index':index_inputs(a)
    else:run(a)
