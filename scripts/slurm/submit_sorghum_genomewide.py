"""Submit genome-wide imputation, guarded by a successful frozen-input preparation."""
import argparse
import json
import math
from pathlib import Path
import subprocess


def submit(args):
    r=subprocess.run(['sbatch','--parsable',*args],capture_output=True,text=True,check=True)
    value=r.stdout.strip().split(';')[0]
    if not value.isdigit():raise ValueError('Unexpected sbatch response: '+r.stdout)
    return int(value)


def main(a):
    if a.output.exists() or a.root.exists():raise FileExistsError('Run/submission already exists; inspect existing jobs')
    if not 1<=a.parallel<=100:raise ValueError('Parallel cap must be 1..100')
    checked=json.loads(Path('sorghum-lipids-work/assembly-02/assembly_audit.json').read_text())
    lengths=checked['references']['GCF_000003195.3_Sorghum_bicolor_NCBIv3']['checks']['chromosome_lengths']
    if set(lengths)!=set(map(str,range(1,11))):raise ValueError('Expected all ten chromosomes')
    n=sum(math.ceil(length/10000000) for length in lengths.values())
    script='scripts/slurm/sorghum_genomewide.sbatch';root=str(a.root.resolve())
    jobs=dict(root=root,windows=n,parallel_cap=a.parallel,chromosomes=10,
              purpose='Full source-reference genotype imputation and DR2 filtering; no lipid model fitting')
    a.output.parent.mkdir(parents=True,exist_ok=True)
    def save():a.output.write_text(json.dumps(jobs,indent=2)+'\n')
    save()
    jobs['freeze']=submit(['--cpus-per-task=1','--mem=6G','--time=00:30:00',script,'freeze',root]);save()
    dep=lambda j:[f'--dependency=afterok:{j}','--kill-on-invalid-dep=yes']
    jobs['preparation_check']=submit([*dep(jobs['freeze']),script,'prepare',root]);save()
    jobs['windows_array']=submit([*dep(jobs['preparation_check']),f'--array=1-{n}%{a.parallel}',script,'task',root]);save()
    jobs['chromosome_merge_array']=submit([*dep(jobs['windows_array']),'--array=1-10%10',script,'merge',root]);save()
    jobs['report']=submit([*dep(jobs['chromosome_merge_array']),'--cpus-per-task=1','--mem=4G','--time=00:30:00',script,'report',root]);save()
    print(json.dumps(jobs,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path.cwd()/'genomewide-v1')
    p.add_argument('--output',type=Path,default=Path('sorghum-lipids-work/genomewide_jobs.json'))
    p.add_argument('--parallel',type=int,default=50)
    main(p.parse_args())
