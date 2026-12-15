"""Verify and export ordinary Qx results without repeating analysis."""
import argparse
from pathlib import Path
import shutil
import numpy as np
from sorghum_lipid_adaptation import read, rows, sha, bh, table, atomic


def main(a):
    m=read(a.root/'manifest.json');done=read(a.root/'complete.json')
    assert done['complete'] and sha(a.root/'all_tests.csv')==done['output_sha256']
    allrows=rows(a.root/'all_tests.csv');lookup={(r['condition'],r['trait'],r['test']):r for r in allrows}
    checks=0;skipped=[];count=0
    names=['ordinary_qx','BIO01','BIO06','aridity_index','BIO17','BIO12']
    for task in range(1,45):
        folder=a.root/'outcomes'/str(task);c=read(folder/'complete.json');assert c['complete']
        if c['status']=='insufficient_loci':
            assert c['n_selected']<5;skipped.append(task);continue
        for name,digest in c['files'].items():assert sha(folder/name)==digest;checks+=1
        result=rows(folder/'tests.csv');assert [r['test'] for r in result]==names
        z=np.load(folder/'null_statistics.npz');assert z['statistics'].shape==(6,m['replicates'])
        assert np.isfinite(z['statistics']).all() and np.linalg.eigvalsh(z['covariance']).min()>0
        for j,r in enumerate(result):
            observed=float(r['statistic']);assert np.isclose(observed,z['observed'][j,0])
            empirical=(1+np.count_nonzero(z['statistics'][j]>=observed))/(m['replicates']+1)
            assert np.isclose(empirical,float(r['matched_snp_empirical_p']))
            original=lookup[(r['condition'],r['trait'],r['test'])]
            for field in r:assert r[field]==original[field]
            if j:assert abs(float(r['ordinary_gls_r']))<=1+1e-10
            count+=1
        audit=rows(folder/'matching_audit.csv');assert sum(int(r['n_selected']) for r in audit)==int(result[0]['n_selected'])
        assert all(int(r['n_controls'])>=int(r['n_selected']) for r in audit)
    assert count==len(allrows)==done['evaluated_tests']
    q=bh([float(r['matched_snp_empirical_p']) for r in allrows],m['planned_tests'])
    assert np.allclose(q,[float(r['q_bh_planned_264']) for r in allrows])
    significant=[r for r in allrows if float(r['q_bh_planned_264'])<.05]
    nominal=[r for r in allrows if float(r['matched_snp_empirical_p'])<.05]
    climate=[r for r in significant if r['test']!='ordinary_qx'];qx=[r for r in significant if r['test']=='ordinary_qx']
    nominal_only=[r for r in nominal if float(r['q_bh_planned_264'])>=.05]
    a.output.mkdir(parents=True,exist_ok=True)
    for filename in ('all_tests.csv','skipped.csv','complete.json'):
        shutil.copy2(a.root/filename,a.output/filename)
    for filename,data in [('fdr05_all_tests.csv',significant),('fdr05_climate.csv',climate),('fdr05_qx.csv',qx),('nominal_tests.csv',nominal),('nominal_only_tests.csv',nominal_only)]:
        table(a.output/filename,data,list(allrows[0]))
    report=dict(verified=True,outcomes=44,eligible_outcomes=44-len(skipped),skipped_tasks=skipped,
        checked_outcome_files=checks,evaluated_tests=count,planned_tests=m['planned_tests'],
        nominal_tests=len(nominal),nominal_only_tests=len(nominal_only),fdr05_tests=len(significant),fdr05_qx=len(qx),fdr05_climate=len(climate),
        fdr05_ratio_qx=sum(r['trait'].startswith('Ratio_') for r in qx),
        fdr05_ratio_climate=sum(r['trait'].startswith('Ratio_') for r in climate),
        replicates=m['replicates'],exact_original_matching=False,
        verification_scope='Outcome checksums, matching availability, positive covariance, saved observed/null statistics, empirical P values and 264-test BH correction; no independent genotype-level recomputation',
        interpretation='Signals under an ordinary MAF-matched null; not robust confirmation given disagreement with source-conditioned pipeline null and unverified matching factors')
    atomic(a.output/'verification.json',report);print(report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    main(p.parse_args())
