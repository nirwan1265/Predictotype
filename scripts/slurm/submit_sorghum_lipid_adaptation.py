"""Submit the calibrated additive-score Qx/temperature pilot, not predicted GWAS."""
import json
from pathlib import Path
import subprocess

def main():
    base=Path.cwd();root=base/'lipid-adaptation-v1';record=base/'lipid_adaptation_jobs.json'
    if root.exists() or record.exists():raise FileExistsError('Inspect existing pilot before resubmitting')
    if not (base/'adaptation-inputs/matched_environment.csv').is_file():raise FileNotFoundError('Upload exact-ID environment audit first')
    (base/'logs').mkdir(exist_ok=True)
    jobs=dict(root=str(root),outcomes=34,method='SAP signed additive effects; Qx and conditional covariance extension; temperature; neutral full-pipeline calibration',
              multispecies_status='paused; unchanged',target_observed_lipids=False)
    def submit(action,parent=None,array=None,mem=None):
        cmd=['sbatch','--parsable']
        if parent:cmd += [f'--dependency=afterok:{parent}','--kill-on-invalid-dep=yes']
        if array:cmd += [f'--array={array}']
        if mem:cmd += [f'--mem={mem}']
        if action in ('test','freeze','report'):cmd += ['--time=00:30:00']
        cmd += ['scripts/slurm/sorghum_lipid_adaptation.sbatch',action,str(root)]
        r=subprocess.run(cmd,capture_output=True,text=True,check=True);job=r.stdout.strip().split(';')[0]
        if not job.isdigit():raise ValueError(r.stdout)
        jobs[action]=int(job);record.write_text(json.dumps(jobs,indent=2)+'\n');return int(job)
    a=submit('test',mem='8G');b=submit('freeze',a,mem='8G');c=submit('prepare',b,mem='48G')
    d=submit('condition',c,'1-2%2');e=submit('score',d,'1-34%34');submit('report',e,mem='8G')
    print(json.dumps(jobs,indent=2))

if __name__=='__main__':main()
