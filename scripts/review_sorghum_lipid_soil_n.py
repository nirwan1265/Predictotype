"""Verify the soil-N extension and export aggregate-only review tables."""
import argparse
from pathlib import Path
import shutil
import numpy as np
from sorghum_lipid_adaptation import read,rows,sha,bh,table,atomic


def main(a):
    m=read(a.root/'manifest.json');done=read(a.root/'complete.json');assert done['complete']
    for name,h in m['soil_inputs'].items():assert sha(a.root/name)==h
    for name,h in done['outputs'].items():assert sha(a.root/name)==h
    data=rows(a.root/'soil_N_tests.csv');expanded=rows(a.root/'expanded_all_tests.csv');lookup={(r['condition'],r['trait'],r['test']):r for r in data}
    checked=0;eligible=0;dropped=0;skipped=[]
    for i in range(1,45):
        folder=a.root/'outcomes'/str(i);c=read(folder/'complete.json');assert c['complete']
        if c['status']!='ok':skipped.append(i);continue
        for name,h in c['files'].items():assert sha(folder/name)==h;checked+=1
        eligible+=1;dropped+=c.get('dropped_unusable_target_loci',0)
        local=rows(folder/'tests.csv');assert [r['test'] for r in local]==['ordinary_qx','soil_N_g_kg']
        z=np.load(folder/'null_statistics.npz');assert z['statistics'].shape==(2,9999)
        assert np.isfinite(z['statistics']).all() and np.linalg.eigvalsh(z['covariance']).min()>0
        for j,r in enumerate(local):
            observed=float(r['statistic']);assert np.isclose(observed,z['observed'][j,0])
            p=(1+np.count_nonzero(z['statistics'][j]>=observed))/10000
            assert np.isclose(p,float(r['matched_snp_empirical_p']))
        r=local[1];saved=lookup[(r['condition'],r['trait'],r['test'])]
        for field in r:assert saved[field]==r[field]
        assert abs(float(r['ordinary_gls_r']))<=1+1e-12 and int(r['groups'])==16
        audit=rows(folder/'matching_audit.csv')
        assert sum(int(r['n_selected']) for r in audit)==int(saved['n_selected'])
        assert all(int(r['n_controls'])>=int(r['n_selected']) for r in audit)
    assert eligible==len(data)==done['evaluated_soil_tests']
    qN=bh([float(r['matched_snp_empirical_p']) for r in data],44)
    assert np.allclose(qN,[float(r['q_bh_soil_N_44']) for r in data])
    q=bh([float(r['matched_snp_empirical_p']) for r in expanded],308)
    assert np.allclose(q,[float(r['q_bh_expanded_308']) for r in expanded])
    extended={(r['condition'],r['trait'],r['test']):r for r in expanded}
    for r in data:assert np.isclose(float(r['q_bh_expanded_308']),float(extended[(r['condition'],r['trait'],r['test'])]['q_bh_expanded_308']))
    # Independently validate complete-case membership and equal-site weighting.
    env=rows(a.root/'inputs/environment_soil_n.csv');byid={r['sample']:r for r in env}
    ids=read(a.targets);assert sha(a.targets)==m['analysis_cohort']['matched_target_ids_sha256']
    W=np.load(a.root/'inputs/soil_group_weights.npy');groups=rows(a.root/'inputs/soil_groups.csv')
    assert W.shape==(16,1435) and np.allclose(W.sum(axis=1),1)
    N=np.array([float(byid[s]['soil_N_g_kg']) if byid[s]['soil_N_g_kg'] not in ('NA','') else np.nan for s in ids])
    assert not np.any(W[:,~np.isfinite(N)]>0)
    for i,g in enumerate(groups):
        members=np.flatnonzero(W[i]>0);sites={}
        for j in members:
            r=byid[ids[j]];assert r['country']==g['country']
            sites.setdefault((r['longitude'],r['latitude']),[]).append(j)
        assert len(members)==int(g['n_accessions']) and len(sites)==int(g['n_sites'])
        for at in sites.values():assert np.allclose(W[i,at],1/(len(sites)*len(at)))
        assert np.isclose(W[i]@np.nan_to_num(N),float(g['soil_N_g_kg']))
    assert np.count_nonzero(W.sum(axis=0))==1121
    significant=[r for r in data if float(r['q_bh_soil_N_44'])<.05 and float(r['q_bh_expanded_308'])<.05]
    nominal=[r for r in data if float(r['matched_snp_empirical_p'])<.05 and r not in significant]
    a.output.mkdir(parents=True,exist_ok=True)
    for name in ['soil_N_tests.csv','expanded_all_tests.csv','skipped.csv','complete.json']:
        shutil.copy2(a.root/name,a.output/name)
    table(a.output/'fdr05_soil_N.csv',significant,list(data[0]));table(a.output/'nominal_only_soil_N.csv',nominal,list(data[0]))
    # Public tables contain no individual target/source records or coordinates.
    for name in ['exposure_correlations.csv','group_audit.csv','extraction_audit.json']:
        shutil.copy2(a.root/'inputs'/name,a.output/name)
    result=dict(verified=True,eligible_outcomes=eligible,skipped_tasks=skipped,outcome_files_verified=checked,
        dropped_target_monomorphic_loci_across_outcomes=dropped,nominal_N=sum(float(r['matched_snp_empirical_p'])<.05 for r in data),
        both_fdr05=len(significant),nominal_only=len(nominal),groups=16,accessions=1121,
        verification='Outcome/input hashes, saved observed/null statistics, empirical P, 44/308-test BH, complete-case membership and equal-site weights; no independent genotype-level statistic reconstruction',
        interpretation='Ordinary MAF-matched score association; soil N strongly covaries with moisture; not proof of N-mediated adaptation')
    atomic(a.output/'verification.json',result);print(result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--targets',type=Path,default=Path('sorghum-lipids-work/moisture-ratios-review-v1/target_ids.json'))
    main(p.parse_args())
