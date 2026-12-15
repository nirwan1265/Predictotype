"""Submit the single topsoil-N exposure with fixed missingness and FDR policies."""
import json
from pathlib import Path
import subprocess
base=Path.cwd();root=base/'lipid-soil-n-v1';record=base/'lipid_soil_n_jobs.json'
if root.exists() or record.exists():raise FileExistsError('Preserve previous soil-N run')
jobs=dict(root=str(root),exposure='SoilGrids total N, 0-5 cm, 1 km; g/kg',outcomes=44,replicates=9999,
    planned_soil_tests=44,expanded_tests=308,expected_groups=16,expected_analyzed_accessions=1121,
    source_models_refitted=False,missing_N_imputed=False)
parent=None
for action in ['test','freeze','run','report']:
 cmd=['sbatch','--parsable']
 if parent:cmd += [f'--dependency=afterok:{parent}','--kill-on-invalid-dep=yes']
 if action=='run':cmd += ['--array=1-44%10']
 else:cmd += ['--time=00:30:00']
 cmd += ['scripts/slurm/sorghum_lipid_soil_n.sbatch',action,str(root)]
 r=subprocess.run(cmd,text=True,capture_output=True,check=True);parent=r.stdout.strip().split(';')[0]
 if not parent.isdigit():raise ValueError(r.stdout)
 jobs[action]=int(parent);record.write_text(json.dumps(jobs,indent=2)+'\n')
print(json.dumps(jobs,indent=2))
