# Maize imputation on NC State HPC (Slurm)

Server workspace: `/share/maize/ntanduk/imputation`.
Data and existing checkpoints are under `Ames_Goodman/`; code is under `Predictotype/`.
Local files are preserved. No jobs are submitted by file transfer.

## Setup (run on the server)

```bash
cd /share/maize/ntanduk/imputation/Predictotype
mkdir -p /share/maize/ntanduk/imputation/logs
conda env create --prefix /usr/local/usrapps/maize/ntanduk/maize-impute --file environments/maize-imputation-hpc.yml
conda activate /usr/local/usrapps/maize/ntanduk/maize-impute
python scripts/maize_hpc_tasks.py collect
```

The environment supplies Python, NumPy, bcftools, zstd and Java 17. The default login-node Java is Java 8, so use this environment. Beagle is copied separately into `../software/`. Conda setup downloads software; it does not run imputation.

## Submit only when ready

```bash
cd /share/maize/ntanduk/imputation/Predictotype
sbatch scripts/slurm/maize_imputation.sbatch
squeue -u "$USER"
```

The array uses 426 tasks, at most 10 concurrently, with 4 CPUs, 16 GB memory and 12 hours per task. Java receives 8 GB. No GPU is needed. The script uses the cluster's default partition/account/QoS; add site-approved directives if required for your allocation. Confirm your project storage quota before submission: filesystem free space does not establish your quota.

Each task covers a 5 Mb core with flanking sequence, preserving the existing local workflow. Already completed chunks are reused after checking completion metadata, core files, settings and the VCF index. Absolute Mac paths in historical provenance are retained and do not prevent reuse. The copied indexes are used directly: do not run the old `index` command merely to relocate them.

Incomplete directories are moved into `maize-genomewide-imputation/partial_archive/` before retries; nothing is deleted. Per-task atomic status files prevent concurrent jobs overwriting the old shared checkpoint. Exclusive per-chunk locks reject duplicate concurrent execution. If Slurm kills a task abruptly, inspect its logs and ensure it has stopped before manually removing its stale `hpc_locks/chr...` directory.

## After the array finishes

```bash
python scripts/maize_hpc_tasks.py collect
```

This writes `hpc_chunk_status.csv`. Only when all 426 cores have completion markers and required files does it write `hpc_core_vcfs.txt`. Review failed tasks individually; sparse-anchor or genotype-quality failures are not silently accepted or relaxed. Re-submit selected task IDs with `sbatch --array=ID1,ID2%10 scripts/slurm/maize_imputation.sbatch` after diagnosing failures. Do not run collection while tasks are being archived/retried.

The initial migration contained 220 completed chunks across chromosomes 1–6, with gaps. It did **not** establish completion of those six chromosomes. Transferred files are not proof of successful imputation.

This remains transductive Ames imputation using Goodman reference genotypes, a provisional uniform genetic map, and limited regional empirical validation. Whole-genome quality must be assessed before downstream prediction. No training, GWAS, or job submission is performed by these setup instructions automatically.
