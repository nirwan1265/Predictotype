"""Synthetic missing-soil/site-weight and actual new-exposure worker checks."""
import csv,tempfile,sys
from pathlib import Path
from argparse import Namespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from sorghum_lipid_soil_n import group_inputs,run
from sorghum_lipid_adaptation import table,atomic,sha

ids=[str(i) for i in range(24)];env=[]
for i,s in enumerate(ids):env.append(dict(sample=s,country=str(i//4),longitude=str(i//2),latitude='0',soil_N_g_kg=str(i//4+.5)))
# One group is entirely missing; no soil or genotype values are invented.
for r in env[-4:]:r['soil_N_g_kg']='NA'
groups,W,audit=group_inputs(env,ids,[str(i) for i in range(6)],set(),3,2)
assert W.shape==(5,24) and np.allclose(W.sum(axis=1),1) and np.all(W[:,-4:]==0)
assert len(groups)==5 and not audit[-1]['included']
# Equal site weights, even with unequal numbers of accessions at the sites.
env2=[dict(r) for r in env];env2[1]['longitude']='0.5'
g2,W2,_=group_inputs(env2,ids,[str(i) for i in range(6)],set(),3,2)
assert np.isclose(W2[0,0],1/3) and np.isclose(W2[0,2],1/6)
with tempfile.TemporaryDirectory() as temp:
 p=Path(temp);parent=p/'parent';g=parent/'genotypes';g.mkdir(parents=True)
 (parent/'CTL').mkdir();(parent/'outcomes/1').mkdir(parents=True)
 source_ids=[str(i) for i in range(40)];atomic(g/'source_ids.json',source_ids);atomic(parent/'CTL/source_ids.json',source_ids)
 rng=np.random.default_rng(4);np.save(g/'source.npy',rng.binomial(2,.25,(1000,40)).astype(float));np.save(g/'target.npy',rng.binomial(2,.25,(1000,24)).astype(float))
 table(g/'markers.csv',[dict(marker=str(i)) for i in range(1000)])
 loci=parent/'outcomes/1/score_loci.csv';table(loci,[dict(marker=str(i),beta=.1*(i+1)) for i in range(5)])
 atomic(loci.parent/'complete.json',dict(files={'score_loci.csv':sha(loci)}))
 table(parent/'tasks.csv',[dict(task=1,condition='CTL',trait='Sum_TG')]);atomic(parent/'manifest.json',dict(environment_names=['BIO01']))
 np.save(p/'soil_W.npy',W);table(p/'soil_groups.csv',groups)
 def attempt(name,values):
  root=p/name;root.mkdir()
  table(p/'soil_groups.csv',[dict(r,soil_N_g_kg=v) for r,v in zip(groups,values)])
  atomic(root/'manifest.json',dict(parent=str(parent),parent_manifest_sha256=sha(parent/'manifest.json'),soil_inputs={},replicates=199,
      environment_names=['soil_N_g_kg'],environment_file=str(p/'soil_groups.csv'),group_weights_file=str(p/'soil_W.npy'),drop_target_monomorphic_score_loci=True))
  run(Namespace(root=root,task=1,replicates=199))
  with (root/'outcomes/1/tests.csv').open() as f:return list(csv.DictReader(f))
 one=attempt('one',[float(r['soil_N_g_kg']) for r in groups]);two=attempt('two',[100*float(r['soil_N_g_kg'])+7 for r in groups])
 assert [r['test'] for r in one]==['ordinary_qx','soil_N_g_kg']
 for a,b in zip(one,two):
  assert np.isclose(float(a['statistic']),float(b['statistic'])) and a['matched_snp_empirical_p']==b['matched_snp_empirical_p']
 assert np.isclose(float(one[1]['ordinary_gls_r']),float(two[1]['ordinary_gls_r']))
print('Soil-N complete-case cohort, equal-site weights, environment override, covariance rebuild and unit/offset invariance passed. Synthetic only.')
