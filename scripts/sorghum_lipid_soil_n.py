"""Single-exposure soil-N extension of the ordinary matched-SNP score analysis.

Same 44 source outcomes; genotype-only geographic cohort QC for missing soil N.
No new source fitting, imputation, depth selection or phenotype transformation.
"""
import argparse
import csv
import math
from pathlib import Path
import shutil
import numpy as np
import sorghum_lipid_original_qx as original
from sorghum_lipid_adaptation import rows,read,sha,table,atomic,bh,stamp

BASE=Path('/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1')


def finite(x):
    try:return math.isfinite(float(x))
    except (ValueError,TypeError):return False


def group_inputs(env,ids,countries,excluded,min_accessions=20,min_sites=10):
    index={r['sample']:r for r in env}
    if len(index)!=len(env) or set(index)!=set(ids):raise ValueError('Environment/target ID mismatch')
    groups=[];weights=[];audit=[]
    for country in countries:
        all_at=[i for i,s in enumerate(ids) if s not in excluded and index[s]['country']==country]
        at=[i for i in all_at if finite(index[ids[i]]['soil_N_g_kg'])]
        sites={}
        for i in at:
            r=index[ids[i]];sites.setdefault((r['longitude'],r['latitude']),[]).append(i)
        keep=len(at)>=min_accessions and len(sites)>=min_sites
        audit.append(dict(country=country,previous_accessions=len(all_at),finite_soil_accessions=len(at),finite_sites=len(sites),included=keep))
        if not keep:continue
        w=np.zeros(len(ids));values=[]
        for site,indices in sites.items():
            v=[float(index[ids[i]]['soil_N_g_kg']) for i in indices]
            if max(v)-min(v)>1e-10:raise ValueError('N differs at the same location')
            for i in indices:w[i]=1/(len(sites)*len(indices))
            values.append(float(np.mean(v)))
        groups.append(dict(country=country,n_accessions=len(at),n_sites=len(sites),soil_N_g_kg=float(np.mean(values))))
        weights.append(w)
    if len(groups)<5:raise ValueError('Too few adequately sampled groups')
    return groups,np.array(weights),audit


def prepare(a):
    parent=a.parent;env=rows(a.inputs/'environment_soil_n.csv');ids=read(parent/'target_ids.json')
    excluded={r['sample'] for r in rows(parent/'outcomes/1/target_additive_scores.csv') if r['excluded_near_match']=='TRUE'}
    groups,W,audit=group_inputs(env,ids,[r['country'] for r in rows(parent/'climate_groups.csv')],excluded)
    np.save(a.inputs/'soil_group_weights.npy',W);table(a.inputs/'soil_groups.csv',groups);table(a.inputs/'group_audit.csv',audit)
    ordered={r['sample']:r for r in env};diagnostics=[]
    nvalues=np.array([float(ordered[s]['soil_N_g_kg']) if finite(ordered[s]['soil_N_g_kg']) else 0 for s in ids])
    for name in ['BIO01','BIO06','aridity_index','BIO17','BIO12']:
        other=np.array([float(ordered[s][name]) for s in ids]);diagnostics.append(dict(exposure=name,n_groups=len(groups),soil_N_group_correlation=float(np.corrcoef(W@nvalues,W@other)[0,1])))
    table(a.inputs/'exposure_correlations.csv',diagnostics)
    report=dict(total_targets=len(ids),finite_N_targets=sum(finite(r['soil_N_g_kg']) for r in env),
        included_groups=len(groups),analyzed_accessions=int(np.count_nonzero(W.sum(axis=0))),
        analyzed_sites=sum(r['n_sites'] for r in groups),unchanged_source_outcomes=44,
        group_policy='Existing country list, exact IDs, near-match exclusions and thresholds: >=20 finite-N accessions and >=10 sites; equal site weights',
        cohort_changed=True,missing_N_imputed=False,unit='g/kg total soil N; topsoil 0-5 cm',
        matched_target_ids_sha256=sha(parent/'target_ids.json'),raster_sha256=sha(a.raster),
        extraction_code_sha256=sha(Path('scripts/extract_lasky_soil_n.R')),
        files={p.name:sha(p) for p in a.inputs.iterdir() if p.is_file() and p.name!='soil_input_audit.json'})
    atomic(a.inputs/'soil_input_audit.json',report);print(report)


def freeze(a):
    # The existing source score/phenotype run is immutable; only group weights
    # and one environmental variable differ in this new run.
    audit=read(a.inputs/'soil_input_audit.json')
    for name,h in audit['files'].items():assert sha(a.inputs/name)==h
    original.freeze(a)
    folder=a.root/'inputs';folder.mkdir()
    for p in a.inputs.iterdir():
        if p.is_file():shutil.copy2(p,folder/p.name)
    shutil.copy2(Path(__file__),a.root/'code/sorghum_lipid_soil_n.py')
    m=read(a.root/'manifest.json');m.update(environment_names=['soil_N_g_kg'],environment_file=str(folder/'soil_groups.csv'),
        group_weights_file=str(folder/'soil_group_weights.npy'),drop_target_monomorphic_score_loci=True,
        planned_tests=44,primary_tests=['soil_N_g_kg'],ordinary_qx_role='diagnostic on reduced N-complete cohort, not an extra primary hypothesis',
        planned_N_tests=44,planned_comprehensive_tests=308,
        previous_ordinary_run=str(a.previous.resolve()),previous_ordinary_completion_sha256=sha(a.previous/'complete.json'),
        soil_inputs={str(p.relative_to(a.root)):sha(p) for p in folder.iterdir() if p.is_file()},
        analysis_cohort=audit,matching_sensitivity='MAF-only null; the previous source-conditioned complete-case climate run is not an equivalent soil-N validation',
        code_sha256={p.name:sha(p) for p in (a.root/'code').iterdir()})
    atomic(a.root/'manifest.json',m)


def run(a):
    m=read(a.root/'manifest.json')
    assert a.replicates==m['replicates']
    for name,h in m['soil_inputs'].items():assert sha(a.root/name)==h
    original.run(a)


def report(a):
    m=read(a.root/'manifest.json');data=[];skipped=[]
    for i in range(1,45):
        folder=a.root/'outcomes'/str(i);c=read(folder/'complete.json');assert c['complete']
        if c['status']!='ok':skipped.append(dict(task=i,status=c['status']));continue
        for name,h in c['files'].items():assert sha(folder/name)==h
        r=rows(folder/'tests.csv');assert [x['test'] for x in r]==['ordinary_qx','soil_N_g_kg']
        data.append(r[1])
    previous=Path(m['previous_ordinary_run']);assert sha(previous/'complete.json')==m['previous_ordinary_completion_sha256']
    done=read(previous/'complete.json');assert sha(previous/'all_tests.csv')==done['output_sha256']
    old=rows(previous/'all_tests.csv')
    allp=[float(r['matched_snp_empirical_p']) for r in old+data];q=bh(allp,m['planned_comprehensive_tests'])
    for r,v in zip(old+data,q):r['q_bh_expanded_308']=float(v)
    for r,v in zip(data,bh([float(r['matched_snp_empirical_p']) for r in data],44)):
        r['q_bh_soil_N_44']=float(v);r['environment_unit']='g/kg total N';r['analysis_accessions']=m['analysis_cohort']['analyzed_accessions']
    table(a.root/'soil_N_tests.csv',data)
    # Keep original correction alongside the expanded family; values are never overwritten upstream.
    for r in old+data:
        r.setdefault('q_bh_planned_264','');r.setdefault('q_bh_soil_N_44','');r.setdefault('environment_unit','');r.setdefault('analysis_accessions','')
    table(a.root/'expanded_all_tests.csv',old+data);table(a.root/'skipped.csv',skipped,['task','status'])
    atomic(a.root/'complete.json',dict(complete=True,outcomes=44,evaluated_soil_tests=len(data),skipped_outcomes=len(skipped),
        nominal_N=sum(float(r['matched_snp_empirical_p'])<.05 for r in data),
        soil_only_fdr05=sum(r['q_bh_soil_N_44']<.05 for r in data),expanded_fdr05_N=sum(r['q_bh_expanded_308']<.05 for r in data),
        cohort=m['analysis_cohort'],outputs={p.name:sha(p) for p in a.root.glob('*.csv')}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','freeze','run','report'])
    p.add_argument('--root',type=Path);p.add_argument('--inputs',type=Path)
    p.add_argument('--parent',type=Path,default=BASE/'lipid-moisture-ratios-v1')
    p.add_argument('--previous',type=Path,default=BASE/'lipid-original-qx-v1')
    p.add_argument('--task',type=int);p.add_argument('--replicates',type=int,default=9999)
    p.add_argument('--raster',type=Path,default=Path.home()/'Documents/Research/data/P_prediction/predictors/nitrogen_0-5cm_mean_1000.tif')
    a=p.parse_args();globals()[a.action](a)
