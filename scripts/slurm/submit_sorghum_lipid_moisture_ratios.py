"""Submit 17 sums and five predefined ratios for moisture/temperature analysis."""
import json
from pathlib import Path
import subprocess

def main():
    base=Path.cwd();root=base/'lipid-moisture-ratios-v1';record=base/'lipid_moisture_ratios_jobs.json'
    if root.exists() or record.exists():raise FileExistsError('Preserve existing extension')
    jobs=dict(root=str(root),outcomes=44,ratios=['DGDG/MGDG','LPC/PC','PA/PC','DG/PC','PC/PE'],
        moisture=['aridity_index','BIO17','BIO12'],all_climate=['BIO01','BIO06','aridity_index','BIO17','BIO12'],
        planned_comprehensive_tests=264,planned_moisture_tests=132,multispecies_status='paused')
    def submit(action,parent=None,array=None):
        cmd=['sbatch','--parsable']
        if parent:cmd += [f'--dependency=afterok:{parent}','--kill-on-invalid-dep=yes']
        if array:cmd += [f'--array={array}']
        if action in ('test','freeze','report'):cmd += ['--mem=8G','--time=00:30:00']
        cmd += ['scripts/slurm/sorghum_lipid_moisture_ratios.sbatch',action,str(root)]
        r=subprocess.run(cmd,capture_output=True,text=True,check=True);job=r.stdout.strip().split(';')[0]
        if not job.isdigit():raise ValueError(r.stdout)
        jobs[action]=int(job);record.write_text(json.dumps(jobs,indent=2)+'\n');return int(job)
    a=submit('test');b=submit('freeze',a);c=submit('score',b,'1-44%44');submit('report',c)
    print(json.dumps(jobs,indent=2))

if __name__=='__main__':main()
