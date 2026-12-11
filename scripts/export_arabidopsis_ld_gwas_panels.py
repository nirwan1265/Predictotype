"""Export both selected SNP panels from genome-wide target VCFs, without fitting.
No cap, resampling, or additional phenotype-based selection is performed.
"""
import argparse
import json
import shutil
from pathlib import Path
import numpy as np
from arabidopsis_imputation_pilot import BASE, read_csv, table
from arabidopsis_genomewide_impute import records, quality, digest
from arabidopsis_trait_cohort import validate_cohort


def selected_ids(path):
    ids=path.read_text().splitlines()
    if len(ids)!=len(set(ids)) or any(not s.strip() for s in ids):raise ValueError('Duplicate/blank selected SNP IDs')
    return set(ids)


def export_panel(root,arm):
    config=json.loads((root/'settings.json').read_text());summary=json.loads((root/'selection_summary.json').read_text())
    selected=selected_ids(root/(arm+'.snps'))
    expected=summary['ld_pruned_snps' if arm=='ld' else 'gwas_selected_snps']
    if len(selected)!=expected:raise ValueError('Selection list/count mismatch')
    if not selected:return dict(selection=arm,status='no_selected_snps',n_snps=0,panel='')
    out=root/(arm+'_panel');stamp=out/'export_complete.json'
    sources=[Path(r['path']) for r in config['files']]
    for r in config['files']:
        f=Path(r['path'])
        if f.stat().st_size!=r['bytes'] or f.stat().st_mtime_ns!=r['mtime_ns']:raise ValueError('Selection inputs changed')
    fingerprint=digest(root/(arm+'.snps'))
    if stamp.exists():
        saved=json.loads(stamp.read_text())
        if saved['selected_sha256']!=fingerprint or saved['selection_settings_sha256']!=digest(root/'settings.json'):raise ValueError('Export settings changed')
        return dict(selection=arm,status='ok',n_snps=len(selected),panel=str(out))
    if out.exists():raise ValueError('Incomplete panel exists: archive or remove that generated panel folder before retrying '+str(out))
    out.mkdir()
    gw=Path(config['genomewide']);parts=[gw/f'chr{c}' for c in '12345']
    roles=list(read_csv(parts[0]/'samples.csv'))
    all_targets=[r['sample'] for r in roles if r['role']=='target']
    if len(all_targets)!=len(set(all_targets)) or set(all_targets)!=set(config.get('genotype_target_ids',config['target_ids'])):
        raise ValueError('Original imputation target membership differs')
    target=[s for s in all_targets if s in set(config['target_ids'])]
    if set(target)!=set(config['target_ids']):raise ValueError('Phenotype targets not in imputed panel')
    target_columns=[all_targets.index(s) for s in target]
    ref={r['sample'] for r in roles if r['role']=='reference'}
    if ref & set(target) or set(config['train_ids']) & set(target):raise ValueError('Source/test overlap')
    if config.get('cohort'):
        cohort=validate_cohort(config['cohort'])
        if set(cohort['train_ids'])!=set(config['train_ids']) or set(cohort['target_ids'])!=set(target):
            raise ValueError('Frozen cohort differs from selection')
    elif not set(config['train_ids'])<=ref:
        raise ValueError('Invalid source membership')
    T=np.empty((len(target),len(selected)),dtype=np.float32);meta=[];qual=[];seen=set();k=0
    for part in parts:
        if list(read_csv(part/'samples.csv'))!=roles:raise ValueError('Chromosome membership differs')
        lookup={r['marker']:r for r in read_csv(part/'variants.csv') if r['marker'] in selected}
        anchors={(r['chromosome'],r['position'],r['reference_marker'],r['reference_A2'],r['reference_A1']) for r in read_csv(part/'anchors_used.csv')}
        for ids,r in records(part/'imputed.vcf.gz'):
            if r[2] not in selected:continue
            if ids!=all_targets or r[2] in seen:raise ValueError('Sample order mismatch or duplicate output marker')
            seen.add(r[2]);keep,anchor,dr2=quality(r,anchors,config['min_dr2'])
            if not keep:raise ValueError('Selected SNP fails original quality criterion')
            row=lookup[r[2]]
            if (row['chromosome'],row['position'],row['ref'],row['alt'])!=(r[0],r[1],r[3],r[4]):raise ValueError('Variant allele mismatch')
            fmt=r[8].split(':')
            if 'DS' not in fmt:raise ValueError('No dosage field')
            ds=np.array([float(cell.split(':')[fmt.index('DS')]) for cell in [r[9+j] for j in target_columns]])
            if not np.all(np.isfinite(ds)) or np.any((ds<0)|(ds>2)):raise ValueError('Invalid dosages')
            T[:,k]=ds;k+=1;meta.append(row);qual.append(dict(**row,beagle_estimated_dr2=dr2))
    if seen!=selected:raise ValueError('Selected SNPs missing from genome-wide output')
    # VCFs are chromosome/position ordered; both source and target use this marker order.
    table(out/'variants.csv',meta,list(meta[0]));table(out/'variant_quality.csv',qual,list(qual[0]))
    table(out/'samples.csv',[r for r in roles if r['role']=='reference' or r['sample'] in set(target)],['sample','role'])
    np.savez_compressed(out/'imputed_dosages.npz',dosage=T,samples=np.array(target),markers=np.array([r['marker'] for r in meta]))
    settings=json.loads((parts[0]/'settings.json').read_text())
    settings.update(scope='Genome-wide '+arm,chromosome='1-5',start=1,end=None,
        trait=config.get('trait','FT10'),
        coverage_note='Complete selected marker set; no SNP cap.',selection=arm,selection_directory=str(root),selected_variants=len(selected))
    (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    shutil.copy2(parts[0]/'input_files.json',out/'input_files.json')
    stamp.write_text(json.dumps(dict(selected_sha256=fingerprint,selection_settings_sha256=digest(root/'settings.json')),indent=2)+'\n')
    print(f'Exported {arm}: {len(selected)} SNPs to {out}',flush=True)
    return dict(selection=arm,status='ok',n_snps=len(selected),panel=str(out))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--selection-dir',type=Path,default=BASE/'atpoly-ld-gwas-rrblup-comparison')
    p.add_argument('--arms',nargs='+',choices=['ld','gwas'],default=['ld','gwas'])
    a=p.parse_args();root=a.selection_dir.resolve()
    results=[export_panel(root,arm) for arm in a.arms]
    table(root/'export_summary.csv',results,['selection','status','n_snps','panel'])
    shutil.copy2(__file__,root/Path(__file__).name)
    print(json.dumps(results,indent=2))


if __name__=='__main__':main()
