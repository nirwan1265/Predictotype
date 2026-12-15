"""Synthetic checks only: ordinary Qx algebra and matched-SNP pipeline."""
import sys,json,csv,tempfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from sorghum_lipid_original_qx import contrasts,statistics,run
from sorghum_lipid_adaptation import sha,atomic,table
from argparse import Namespace

C=contrasts(4);assert np.allclose(C@C.T,np.eye(3));assert np.allclose(C@np.ones(4),0)
z=np.array([1.,2.,3.]);x=np.array([2.,-1.,1.]);I=np.eye(3)
s,r=statistics(z,2.,I,x[:,None]);assert np.isclose(s[0,0],7)
assert np.isclose(r[0,0],(x@z)/np.sqrt((x@x)*(z@z)))
s2,r2=statistics(z*3,18.,I,x[:,None]);assert np.allclose(s,s2) and np.allclose(r,r2)
assert np.allclose(statistics(-z,2.,I,x[:,None])[1],-r)
with tempfile.TemporaryDirectory() as temp:
 p=Path(temp);parent=p/'parent';g=parent/'genotypes';g.mkdir(parents=True)
 (parent/'CTL').mkdir();(parent/'outcomes/1').mkdir(parents=True)
 ids=[str(i) for i in range(40)];atomic(g/'source_ids.json',ids);atomic(parent/'CTL/source_ids.json',ids)
 rng=np.random.default_rng(4);S=rng.binomial(2,.25,(1000,40)).astype(float);T=rng.binomial(2,.25,(1000,24)).astype(float)
 np.save(g/'source.npy',S);np.save(g/'target.npy',T)
 W=np.zeros((6,24))
 for i in range(6):W[i,i*4:i*4+4]=.25
 np.save(g/'group_weights.npy',W)
 table(g/'markers.csv',[dict(marker=str(i)) for i in range(1000)])
 loci=parent/'outcomes/1/score_loci.csv';table(loci,[dict(marker=str(i),beta=.1*(i+1)) for i in range(5)])
 atomic(loci.parent/'complete.json',dict(files={'score_loci.csv':sha(loci)}))
 table(parent/'tasks.csv',[dict(task=1,condition='CTL',trait='Sum_TG')])
 table(parent/'climate_groups.csv',[dict(BIO01=i) for i in range(6)])
 atomic(parent/'manifest.json',dict(environment_names=['BIO01']))
 def attempt(name):
  root=p/name;root.mkdir();atomic(root/'manifest.json',dict(parent=str(parent),parent_manifest_sha256=sha(parent/'manifest.json')))
  run(Namespace(root=root,task=1,replicates=199))
  with (root/'outcomes/1/tests.csv').open() as f:return list(csv.DictReader(f))
 first=attempt('first');assert len(first)==2 and all(0<float(r['matched_snp_empirical_p'])<=1 for r in first)
 # Complement every counted allele and negate effects: biological score is identical.
 np.save(g/'source.npy',2-S);np.save(g/'target.npy',2-T)
 table(loci,[dict(marker=str(i),beta=-.1*(i+1)) for i in range(5)])
 atomic(loci.parent/'complete.json',dict(files={'score_loci.csv':sha(loci)}))
 second=attempt('complement')
 for a,b in zip(first,second):
  assert np.isclose(float(a['statistic']),float(b['statistic']))
  assert a['matched_snp_empirical_p']==b['matched_snp_empirical_p']
print('Original Qx algebra, scale/sign behavior, matched-null pipeline and allele-complement invariance passed. Synthetic data only.')
