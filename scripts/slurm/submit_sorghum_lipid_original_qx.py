"""Submit separate ordinary Qx/MAF-matched SNP analyses; preserve prior pilots."""
import json
from pathlib import Path
import subprocess

base=Path.cwd();root=base/'lipid-original-qx-v1';record=base/'lipid_original_qx_jobs.json'
if root.exists() or record.exists():raise FileExistsError('Preserve existing run')
record_data=dict(root=str(root),replicates=9999,outcomes=44,planned_tests=264,
    source_conditioning=False,matching='source MAF in 0.02 bins',
    exact_original_matching=False,missing_matching_factors=['imputation status','B value'])
previous=None
for action in ['test','freeze','run','report']:
 cmd=['sbatch','--parsable']
 if previous:cmd += [f'--dependency=afterok:{previous}','--kill-on-invalid-dep=yes']
 if action=='run':cmd += ['--array=1-44%10']
 cmd += ['scripts/slurm/sorghum_lipid_original_qx.sbatch',action,str(root)]
 result=subprocess.run(cmd,text=True,capture_output=True,check=True)
 previous=result.stdout.strip().split(';')[0]
 if not previous.isdigit():raise ValueError(result.stdout)
 record_data[action]=int(previous);record.write_text(json.dumps(record_data,indent=2)+'\n')
print(json.dumps(record_data,indent=2))
