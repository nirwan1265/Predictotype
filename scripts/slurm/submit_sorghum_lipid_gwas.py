"""Submit 17 class sums and 136 non-reciprocal log-ratios for 18 score sets."""
import json
from pathlib import Path
import subprocess


def main():
    root=Path.cwd()/'lipid-gwas-v1';dest=Path('sorghum-lipids-work/lipid_gwas_jobs.json')
    if root.exists() or dest.exists():raise FileExistsError('Lipid GWAS already submitted')
    jobs=dict(root=str(root.resolve()),sums=17,unique_ratios=136,planned_scans=2754,batches=162,parallel_cap=50)
    def save():dest.write_text(json.dumps(jobs,indent=2)+'\n')
    def submit(args):
        r=subprocess.run(['sbatch','--parsable',*args],capture_output=True,text=True,check=True)
        job=r.stdout.strip().split(';')[0]
        if not job.isdigit():raise ValueError(r.stdout)
        return int(job)
    script='scripts/slurm/sorghum_lipid_gwas.sbatch';run=str(root.resolve());save()
    dep=lambda j,kind='afterok':[f'--dependency={kind}:{j}','--kill-on-invalid-dep=yes']
    jobs['freeze']=submit(['--time=01:00:00',script,'freeze',run]);save()
    jobs['prepare']=submit([*dep(jobs['freeze']),'--array=1-10%10','--mem=16G',script,'prepare',run]);save()
    jobs['design']=submit([*dep(jobs['prepare']),'--time=04:00:00',script,'design',run]);save()
    jobs['rotate']=submit([*dep(jobs['design']),'--array=1-10%10','--mem=16G',script,'rotate',run]);save()
    jobs['ready']=submit([*dep(jobs['rotate']),'--time=02:00:00',script,'ready',run]);save()
    jobs['scans']=submit([*dep(jobs['ready']),'--array=1-162%50',script,'scan',run]);save()
    jobs['report']=submit([*dep(jobs['scans'],'afterany'),'--time=02:00:00',script,'report',run]);save()
    print(json.dumps(jobs,indent=2))


if __name__=='__main__':main()
