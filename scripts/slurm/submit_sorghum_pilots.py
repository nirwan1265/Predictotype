"""Submit bounded imputation checks after a successful reconstructed target panel."""
import argparse
import json
from pathlib import Path
import subprocess


def submit(arguments):
    result=subprocess.run(['sbatch','--parsable',*arguments],capture_output=True,text=True,check=True)
    identifier=result.stdout.strip().split(';')[0]
    if not identifier.isdigit():raise ValueError('Unexpected sbatch response: '+result.stdout)
    return int(identifier)


def main(a):
    if a.output.exists():raise FileExistsError('Submission manifest already exists; inspect existing jobs')
    script=Path('scripts/slurm/sorghum_imputation_pilot.sbatch')
    if not script.exists():raise FileNotFoundError(script)
    jobs=dict(reconstruction=a.reconstruction_job,purpose='Regional genotype validation only; no phenotype fitting or genome-wide imputation')
    a.output.parent.mkdir(parents=True,exist_ok=True)
    # Persist each returned ID immediately, including if a later submission fails.
    a.output.write_text(json.dumps(jobs,indent=2)+'\n')
    jobs['regional_preparation']=submit(['--array=1-3%3',f'--dependency=afterok:{a.reconstruction_job}',
                                        '--kill-on-invalid-dep=yes',str(script),'prepare'])
    a.output.write_text(json.dumps(jobs,indent=2)+'\n')
    jobs['regional_validation']=submit(['--array=1-3%3',f'--dependency=afterok:{jobs["regional_preparation"]}',
                                       '--kill-on-invalid-dep=yes',str(script),'run'])
    a.output.write_text(json.dumps(jobs,indent=2)+'\n')
    print(json.dumps(jobs,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reconstruction-job',type=int,required=True)
    p.add_argument('--output',type=Path,default=Path('sorghum-lipids-work/pilot_jobs.json'))
    a=p.parse_args()
    if a.reconstruction_job<=0:p.error('Provide a valid reconstruction job ID')
    main(a)
