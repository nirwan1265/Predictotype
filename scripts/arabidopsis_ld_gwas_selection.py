"""Training-only source QC, LD pruning and R/rrBLUP mixed-model GWAS.
Default selection-only run: no target phenotypes, no prediction models, no SNP cap.
Completed stages are reused with identical inputs/settings. User runs this script.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from arabidopsis_imputation_pilot import BASE, read_csv, table
from arabidopsis_genomewide_impute import records, quality, digest
from prepare_atpoly_external_prediction import phenotype_dict
from arabidopsis_trait_cohort import load_cohort, source_cohort


def resolve_tool(name, explicit=None):
    """Respect explicit paths; otherwise search PATH and likely local installations."""
    if explicit:
        candidates=[os.path.expanduser(explicit)]
    else:
        candidates=[name]
        if name=='plink':
            candidates.append(str(Path.home()/'Documents/software/plink_mac_20231211/plink'))
        elif name=='Rscript':
            candidates.extend(['/usr/local/bin/Rscript',
                '/Library/Frameworks/R.framework/Resources/bin/Rscript',
                '/opt/homebrew/bin/Rscript'])
    for candidate in dict.fromkeys(candidates):
        found=shutil.which(candidate)
        if found:return found,candidates
    return None,candidates


def stage(root,name,command,expected,threads):
    stamp=root/(name+'.done.json')
    expected=[Path(p) for p in expected]
    if stamp.exists():
        if not all(p.is_file() for p in expected):raise ValueError('Missing completed stage outputs: '+name)
        return
    print('Running',name,flush=True)
    (root/(name+'.command.json')).write_text(json.dumps(command,indent=2)+'\n')
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS=str(threads),OMP_NUM_THREADS=str(threads))
    log_path=root/(name+'.console.log')
    print('  Log:',log_path,flush=True)
    with log_path.open('w') as log:
        try:
            subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,env=env,check=True)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f'{name} failed (exit {exc.returncode}); inspect {log_path}') from exc
    if not all(p.is_file() and p.stat().st_size>0 for p in expected):
        raise ValueError('Expected output missing/empty for '+name)
    stamp.write_text(json.dumps(dict(outputs=[str(p) for p in expected]),indent=2)+'\n')


def source_samples(fam,reference,targets,phenotypes):
    ids=[r[1] for r in fam]
    if len(ids)!=len(set(ids)) or reference & targets:raise ValueError('Duplicate or overlapping sample IDs')
    selected=[r for r in fam if r[1] in reference and r[1] in phenotypes]
    if len(selected)<10 or any(r[1] in targets for r in selected):raise ValueError('Invalid source training set')
    return selected


def parse_gwas(path,threshold):
    selected=[];seen=set();finite=invalid=0
    with path.open() as f:
        names=f.readline().split()
        if not {'rs','p_value'}<=set(names):raise ValueError('R GWAS output lacks rs/p_value')
        for line in f:
            values=line.split()
            if not values:continue
            if len(values)!=len(names):raise ValueError('Malformed association row')
            r=dict(zip(names,values));s=r['rs']
            if s in seen:raise ValueError('Duplicate association marker')
            seen.add(s)
            try:p=float(r['p_value'])
            except ValueError:p=math.nan
            if not math.isfinite(p) or not 0<=p<=1:invalid+=1;continue
            finite+=1
            if p<threshold:selected.append(s)
    return selected,dict(association_rows=len(seen),finite_p_values=finite,invalid_p_values=invalid)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cohort',type=Path,help='Frozen trait-specific source/test manifest; target outcome values are not read')
    p.add_argument('--ld-only',action='store_true',help='Run source QC and LD only; skip source PCA and GWAS entirely')
    p.add_argument('--genomewide',type=Path,default=BASE/'atpoly-genomewide-imputation')
    p.add_argument('--source-phenotypes',type=Path,default=BASE/'1001-ft10-qc-ld-154987b92dd18/matched_FT10.csv')
    p.add_argument('--output',type=Path,default=BASE/'atpoly-ld-gwas-rrblup-comparison')
    p.add_argument('--plink',default=os.getenv('PLINK_BIN'),help='Explicit PLINK path; otherwise discover automatically')
    p.add_argument('--rscript',default=os.getenv('RSCRIPT_BIN'),help='Rscript path; use the R installation containing rrBLUP and data.table')
    p.add_argument('--block-size',type=int,default=2048,help='Markers read per R block; changes memory usage, not marker selection')
    p.add_argument('--check-tools',action='store_true',help='Report executable discovery only; do not read genotype data or run analyses')
    p.add_argument('--ld-r2',type=float,default=.2);p.add_argument('--window-kb',type=int,default=50)
    p.add_argument('--p-threshold',type=float,default=.05);p.add_argument('--min-dr2',type=float,default=.8)
    p.add_argument('--threads',type=int,default=2);p.add_argument('--memory-mb',type=int,default=8000)
    a=p.parse_args()
    if not 0<a.ld_r2<1 or not 0<a.p_threshold<1 or not 0<=a.min_dr2<=1 or a.window_kb<1 or a.threads<1 or a.memory_mb<1 or a.block_size<1:p.error('Invalid controls')
    plink,plink_paths=resolve_tool('plink',a.plink);rscript,rscript_paths=resolve_tool('Rscript',a.rscript)
    if a.check_tools:
        print(json.dumps(dict(plink=plink,rscript=rscript,ready=bool(plink and (a.ld_only or rscript)),
            note=('Discovery only; LD-only selection needs PLINK, not R. No executables or analyses run.' if a.ld_only else
                  'Discovery only; R packages are checked when starting selection. No executables or analyses run.'),
            searched=dict(plink=plink_paths,rscript=rscript_paths)),indent=2))
        return
    if not plink or (not a.ld_only and not rscript):
        missing=[]
        if not plink:missing.append('PLINK missing: set --plink /absolute/path/to/plink')
        if not rscript:missing.append('Rscript missing: install R or set --rscript /absolute/path/to/Rscript')
        p.error('; '.join(missing)+f'. Found PLINK: {plink or "none"}; Rscript: {rscript or "none"}. Use --check-tools for searched paths.')
    r_runner=Path(__file__).resolve().with_name('arabidopsis_rrblup_gwas.R')
    # Dependency check only, before reading large inputs or launching PLINK.
    check=subprocess.CompletedProcess([],0,stdout='Not required: LD-only selection') if a.ld_only else subprocess.run([rscript,'--vanilla','-e',
        'for(p in c("rrBLUP","data.table")) {if(!requireNamespace(p,quietly=TRUE)) stop("Install R package: ",p); cat(p,as.character(packageVersion(p)),"\\n")}'],
        stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if check.returncode: p.error('R dependency check failed:\n'+check.stdout)
    root=a.output.resolve();gw=a.genomewide.resolve();parts=[gw/f'chr{c}' for c in '12345']
    if not (gw/'genomewide_counts.json').is_file() or not all((d/'complete.json').is_file() for d in parts):
        raise ValueError('Genome-wide imputation not complete')
    first=list(read_csv(parts[0]/'samples.csv'))
    for part in parts[1:]:
        if list(read_csv(part/'samples.csv'))!=first:raise ValueError('Chromosome sample membership differs')
    reference={r['sample'] for r in first if r['role']=='reference'};targets={r['sample'] for r in first if r['role']=='target'}
    settings=json.loads((parts[0]/'settings.json').read_text());filtered=Path(settings['filtered_pilot'])
    audit=Path(json.loads((filtered/'settings.json').read_text())['audit'])
    data=Path(json.loads((audit/'summary.json').read_text())['reference_directory'])
    prefix=data/'arabidopsis_1001'
    for r in json.loads((parts[0]/'input_files.json').read_text()):
        f=Path(r['path'])
        if f.suffix in ('.bed','.bim','.fam') and (f.stat().st_size!=r['bytes'] or f.stat().st_mtime_ns!=r['mtime_ns']):
            raise ValueError('Source genotypes changed since imputation')
    fam=[r.split() for r in prefix.with_suffix('.fam').read_text().splitlines()]
    # Only SOURCE labels loaded. No AtPoly phenotype values are read here.
    genotype_targets=set(targets)
    cohort=load_cohort(a.cohort) if a.cohort else None
    trait=cohort['trait'] if cohort else 'FT10'
    if trait=='BIO12' and not a.ld_only:raise ValueError('Rainfall uses LD-only selection; pass --ld-only')
    if trait in ('STOMATAL_DENSITY','STOMATAL_SIZE','RAFFINOSE_32C') and not a.ld_only:
        raise ValueError('This trait uses LD-only selection; pass --ld-only')
    if cohort and a.source_phenotypes.resolve()!=Path(cohort['source_phenotypes']).resolve():
        raise ValueError('Source phenotype path differs from cohort')
    sy=phenotype_dict(read_csv(a.source_phenotypes),'IID',trait)
    if cohort:
        allowed,targets=source_cohort(cohort,[r[1] for r in fam],reference,genotype_targets,sy)
    else:
        allowed=reference
    train=source_samples(fam,allowed,targets,sy)
    inputs=[prefix.with_suffix('.'+ext) for ext in ('bed','bim','fam')]+[part/'imputed.vcf.gz' for part in parts]
    config=dict(genomewide=str(gw),source_phenotypes=str(a.source_phenotypes.resolve()),phenotype_sha256=digest(a.source_phenotypes),
        train_ids=[r[1] for r in train],target_ids=sorted(targets),min_dr2=a.min_dr2,
        trait=trait,cohort=cohort,genotype_target_ids=sorted(genotype_targets),
        cohort_guard_sha256=digest(Path(__file__).with_name('arabidopsis_trait_cohort.py')),
        maf=.01,max_missing=.05,ld_r2=a.ld_r2,window_kb=a.window_kb,step=1,p_threshold=a.p_threshold,
        n_pcs=3,plink=plink,rscript=rscript,gwas_backend='rrBLUP_P3D_blockwise_GLS',
        block_size=a.block_size,r_code_sha256=digest(r_runner),r_packages=check.stdout,threads=a.threads,memory_mb=a.memory_mb,code_sha256=digest(Path(__file__)),
        files=[dict(path=str(f),bytes=f.stat().st_size,mtime_ns=f.stat().st_mtime_ns) for f in inputs])
    if a.ld_only:
        config.update(selection_arms=['ld'],gwas_backend=None,p_threshold=None,n_pcs=0,r_code_sha256=None)
    root.mkdir(parents=True,exist_ok=True);cp=root/'settings.json'
    if cp.exists() and json.loads(cp.read_text())!=config:raise ValueError('Inputs/settings changed; choose a new --output')
    cp.write_text(json.dumps(config,indent=2)+'\n')
    shutil.copy2(__file__,root/Path(__file__).name)
    shutil.copy2(r_runner,root/r_runner.name)
    for label,cmd in [('plink',[plink,'--version']),('R',[rscript,'--version'])]:
        if a.ld_only and label=='R':continue
        if not (root/(label+'_version.txt')).exists():
            r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,check=True)
            (root/(label+'_version.txt')).write_text(r.stdout)
    if 'PLINK v1.9' not in (root/'plink_version.txt').read_text():raise ValueError('PLINK 1.9 required')
    with (root/'source.keep').open('w') as keep,(root/'source.pheno').open('w') as phen:
        for r in train:keep.write(f'{r[0]}\t{r[1]}\n');phen.write(f'{r[0]}\t{r[1]}\t{sy[r[1]]}\n')
    table(root/'source_training_phenotypes.csv',[{'sample':r[1],trait:sy[r[1]]} for r in train],['sample',trait])
    pool=root/'quality_pool.snps'
    if not (root/'quality_pool.done.json').exists():
        print('Reading genotype-quality pool from chromosome VCFs...',flush=True);n=0
        with pool.open('w') as f:
            for part in parts:
                anchors={(r['chromosome'],r['position'],r['reference_marker'],r['reference_A2'],r['reference_A1']) for r in read_csv(part/'anchors_used.csv')}
                for ids,r in records(part/'imputed.vcf.gz'):
                    if set(ids)!=genotype_targets or len(ids)!=len(genotype_targets):raise ValueError('VCF target mismatch')
                    if quality(r,anchors,a.min_dr2)[0]:f.write(r[2]+'\n');n+=1
        if not n:raise ValueError('Empty quality pool')
        (root/'quality_pool.done.json').write_text(json.dumps(dict(n_markers=n))+'\n')
    common=['--chr-set','5','--autosome','--allow-no-sex','--keep-allele-order','--memory',str(a.memory_mb),'--threads',str(a.threads)]
    src=root/'source_qc';ld=root/'source_ld';prune=root/'ld_prune'
    stage(root,'source_qc',[plink,'--bfile',str(prefix),'--keep',str(root/'source.keep'),'--pheno',str(root/'source.pheno'),
        '--extract',str(pool),'--maf','0.01','--geno','0.05','--make-bed','--out',str(src)]+common,
        [str(src)+'.bed',str(src)+'.bim',str(src)+'.fam'],a.threads)
    sf=[r.split() for r in Path(str(src)+'.fam').read_text().splitlines()]
    if {r[1] for r in sf}!={r[1] for r in train} or len(sf)!=len(train):raise ValueError('Source sample membership changed')
    if any(not math.isclose(float(r[5]),sy[r[1]],rel_tol=1e-5,abs_tol=1e-5) for r in sf):raise ValueError('FAM phenotypes misaligned')
    stage(root,'ld_prune',[plink,'--bfile',str(src),'--indep-pairwise',f'{a.window_kb}kb','1',str(a.ld_r2),'--out',str(prune)]+common,
        [str(prune)+'.prune.in'],a.threads)
    stage(root,'ld_dataset',[plink,'--bfile',str(src),'--extract',str(prune)+'.prune.in','--make-bed','--out',str(ld)]+common,
        [str(ld)+'.bed',str(ld)+'.bim',str(ld)+'.fam'],a.threads)
    lf=[r.split() for r in Path(str(ld)+'.fam').read_text().splitlines()]
    if [r[:2] for r in lf]!=[r[:2] for r in sf]:raise ValueError('Kinship/source FAM order differs')
    if a.ld_only:
        shutil.copy2(Path(str(prune)+'.prune.in'),root/'ld.snps')
        with (root/'ld.snps').open() as f:ld_count=sum(1 for _ in f)
        with Path(str(src)+'.bim').open() as f:qc_count=sum(1 for _ in f)
        counts=dict(trait=trait,source_samples=len(sf),target_samples=len(targets),
            quality_pool=json.loads((root/'quality_pool.done.json').read_text())['n_markers'],
            source_qc_snps=qc_count,ld_pruned_snps=ld_count,gwas_selected_snps=None,
            selection_arms=['ld'],gwas_run=False,no_snp_cap=True,output_dir=str(root),
            dense_matrix_gib_lower_bound=dict(ld=round((len(sf)+len(targets))*ld_count*8/1024**3,3)),
            design='Source genotype QC and LD only. No source GWAS or phenotype-based SNP selection.')
        (root/'selection_summary.json').write_text(json.dumps(counts,indent=2)+'\n')
        print(json.dumps(counts,indent=2));return
    stage(root,'pca',[plink,'--bfile',str(ld),'--pca','3','--out',str(root/'pcs')]+common,
        [root/'pcs.eigenvec',root/'pcs.eigenval'],a.threads)
    pcs={tuple(r[:2]):r[2:] for r in [line.split() for line in (root/'pcs.eigenvec').read_text().splitlines()]}
    cov=np.array([[1]+[float(v) for v in pcs[tuple(r[:2])]] for r in sf])
    if cov.shape!=(len(sf),4) or not np.isfinite(cov).all() or np.linalg.matrix_rank(cov)!=4:raise ValueError('Invalid covariates')
    np.savetxt(root/'covariates.txt',cov,fmt='%.12g')
    stage(root,'gwas',[rscript,'--vanilla',str(r_runner),str(root),str(a.block_size),trait],
        [root/'gwas.assoc.txt',root/'kinship.rds',root/'gwas_null.rds',root/'gwas_R_session.txt'],a.threads)
    selected,stats=parse_gwas(root/'gwas.assoc.txt',a.p_threshold)
    (root/'gwas.snps').write_text(''.join(s+'\n' for s in selected))
    shutil.copy2(Path(str(prune)+'.prune.in'),root/'ld.snps')
    ld_count=sum(1 for _ in (root/'ld.snps').open());qc_count=sum(1 for _ in Path(str(src)+'.bim').open())
    if not selected:print('No SNP passed GWAS. GWAS prediction arm must be reported as unavailable; no threshold fallback.',flush=True)
    if stats['association_rows']!=qc_count:raise ValueError('GWAS output row count differs from source QC input')
    counts=dict(trait=trait,source_samples=len(sf),target_samples=len(targets),quality_pool=json.loads((root/'quality_pool.done.json').read_text())['n_markers'],
        source_qc_snps=qc_count,ld_pruned_snps=ld_count,gwas_selected_snps=len(selected),**stats,
        no_snp_cap=True,output_dir=str(root),
        dense_matrix_gib_lower_bound={name:round((len(sf)+len(targets))*n*8/1024**3,3) for name,n in [('ld',ld_count),('gwas',len(selected))]},
        memory_note='Single dense genotype matrix only. Actual R/model memory is several times higher; no automatic thinning.',
        design='Fixed LD and p-value thresholds. No tuning or target phenotype access. Source labels used only for GWAS.',
        gwas_backend='rrBLUP_P3D_blockwise_GLS',
        note='R rrBLUP null mixed model; GLS F tests with source-mean imputation. Collinear/unusable markers have NA p-values. Kinship is genome-wide, not LOCO.')
    (root/'selection_summary.json').write_text(json.dumps(counts,indent=2)+'\n');print(json.dumps(counts,indent=2))


if __name__=='__main__':main()
