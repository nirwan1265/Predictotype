"""Synthetic checks for coordinate conventions, missing calls and pilot isolation."""
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from sorghum_liftover_audit import map_site
import sorghum_imputation_pilot as pilot


class Chain:
    def __init__(self,hits):self.hits=hits
    def convert_coordinate(self,c,p):return self.hits.get((c,p),[])


forward=Chain({('1',0):[('1',5,'-',1)]})
reverse=Chain({('1',5):[('1',0,'-',1)]})
assert map_site(forward,reverse,'1',1)==(('1',6,'-'),'mapped')
assert map_site(forward,reverse,'1',2)==(None,'unmapped')
assert map_site(forward,Chain({('1',5):[('1',1,'-',1)]}),'1',1)[1]=='not_unique_reciprocal'
assert pilot.decode(['0/0','1|0','./.','1','.','1/1','0/.']).tolist()==[0,1,-1,-1,-1,2,-1]

with tempfile.TemporaryDirectory() as tmp:
    out=Path(tmp);rng=np.random.default_rng(123)
    G=rng.choice([0,2],size=(600,20)).astype(np.int8)
    G[0,:]=1  # Constant heterozygous reference marker must be removed.
    positions=np.arange(1,601);alleles={int(p):('A','C') for p in positions}
    a=SimpleNamespace(output=out,maf=.01,max_missing=.05,start=1,end=601,buffer=20,
        seed=123,holdout_indices=np.arange(4),pattern_indices=np.arange(4),target_indices=np.arange(6),
        chromosome='Chr01',chromosome_length=1000,prepare_only=True,ne=100000,cm_per_mb=1.)
    anchor_positions=np.arange(1,601,2)
    anchor_calls=rng.choice([0,2],size=(len(anchor_positions),6)).astype(np.int8)
    pilot.validate(a,'heldout_sap',[f'S{i}' for i in range(20)],np.arange(4,20),[f'S{i}' for i in range(4)],
                   positions,alleles,G,anchor_calls,anchor_positions)
    pilot.validate(a,'masked_lasky',[f'S{i}' for i in range(20)],np.arange(20),[f'T{i}' for i in range(6)],
                   positions,alleles,G,anchor_calls,anchor_positions)
    for name in ('heldout_sap','masked_lasky'):
        truth=np.load(out/name/'hidden_truth.npz')
        assert len(truth['dosage'])>=20
        with (out/name/'reference.vcf').open() as f:
            lines=f.read().splitlines()
        ref_ids=next(line for line in lines if line.startswith('#CHROM')).split('\t')[9:]
        assert not set(ref_ids)&set(truth['samples'])
        assert not any(line.startswith('Chr01\t1\t') for line in lines)
print('Sorghum coordinate, missing-genotype and isolated pilot preparation checks passed. No imputation or phenotype models fitted.')
