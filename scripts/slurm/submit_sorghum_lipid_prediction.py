"""Submit source LD panels, then all nine models for CTL/LIN lipid class sums."""
import argparse
import json
from pathlib import Path
import subprocess


def submit(args):
    r=subprocess.run(['sbatch','--parsable',*args],capture_output=True,text=True,check=True)
    job=r.stdout.strip().split(';')[0]
    if not job.isdigit():raise ValueError(r.stdout)
    return int(job)


def main(a):
    if a.root.exists() or a.output.exists():raise FileExistsError('Inspect existing run before submitting again')
    if not 1<=a.parallel<=100:raise ValueError('Concurrency must be 1..100')
    jobs=dict(root=str(a.root.resolve()),requested_fits=306,parallel_cap=a.parallel)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    def save():a.output.write_text(json.dumps(jobs,indent=2)+'\n')
    script='scripts/slurm/sorghum_lipid_prediction.sbatch';root=jobs['root'];save()
    dep=lambda j,kind='afterok':[f'--dependency={kind}:{j}','--kill-on-invalid-dep=yes']
    jobs['freeze']=submit(['--mem=4G','--time=00:30:00',script,'freeze',root]);save()
    jobs['panels']=submit([*dep(jobs['freeze']),'--array=1-20%20','--mem=16G',script,'panel',root]);save()
    jobs['ready']=submit([*dep(jobs['panels']),'--mem=4G','--time=02:00:00',script,'ready',root]);save()
    jobs['models']=submit([*dep(jobs['ready']),f'--array=1-306%{a.parallel}',script,'worker',root]);save()
    jobs['report']=submit([*dep(jobs['models'],'afterany'),'--mem=8G','--time=01:00:00',script,'report',root]);save()
    print(json.dumps(jobs,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path.cwd()/'lipid-prediction-v1')
    p.add_argument('--output',type=Path,default=Path('sorghum-lipids-work/prediction_jobs.json'))
    p.add_argument('--parallel',type=int,default=30)
    main(p.parse_args())
