"""Submit the frozen multi-trait batch once from the HPC working directory."""
import csv
import json
import subprocess
from pathlib import Path


def submit(*args):
    return subprocess.check_output(['sbatch','--parsable',*args],text=True).strip().split(';')[0]


def main():
    path=Path('trait_batch_jobs.json')
    if path.exists():
        raise FileExistsError('Submission manifest exists. Inspect jobs instead of resubmitting.')
    with open('trait_inputs/experiments.csv') as f: experiments=list(csv.DictReader(f))
    with open('trait_inputs/workers.csv') as f: workers=list(csv.DictReader(f))
    assert len(workers)==9*len(experiments)
    # A single worker array enforces the global 50-task cap across traits/models.
    script='scripts/slurm/maize_new_target_traits.sbatch'
    jobs=dict(state='submitting',experiments=len(experiments),model_workers=len(workers))
    def save():path.write_text(json.dumps(jobs,indent=2)+'\n')
    save()
    jobs['prepare']=submit(f'--array=1-{len(experiments)}%8',script,'prepare');save()
    jobs['freeze']=submit('--dependency=afterok:'+jobs['prepare'],'--kill-on-invalid-dep=yes',script,'freeze');save()
    jobs['workers']=submit(f'--array=1-{len(workers)}%50','--dependency=afterok:'+jobs['freeze'],
                            '--kill-on-invalid-dep=yes',script,'worker');save()
    jobs['finalize']=[]
    for e in experiments:
        selected=[w for w in workers if w['experiment']==e['experiment']]
        assert len(selected)==9
        dependency='afterany:'+':'.join(jobs['workers']+'_'+w['worker'] for w in selected)
        job=submit('--dependency='+dependency,'--kill-on-invalid-dep=yes',script,'finalize',e['experiment'])
        jobs['finalize'].append(dict(experiment=e['experiment'],trait=e['trait'],target=e['target'],job=job));save()
    jobs['report']=submit('--dependency=afterany:'+':'.join(e['job'] for e in jobs['finalize']),
        '--kill-on-invalid-dep=yes',script,'report');save()
    jobs['state']='submitted';save()
    print(json.dumps(jobs,indent=2))


if __name__=='__main__':main()
