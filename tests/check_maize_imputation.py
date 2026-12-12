"""Synthetic preparation/scoring tests only. No real genotypes or Java/Beagle runs."""
import argparse
import contextlib
import csv
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import maize_imputation as m

assert m.recode(np.array([0,1,2,-1]),'C','A','A','C')[0].tolist()==[2,1,0,-1]
assert m.recode(np.array([0]),'G','T','A','C')[0] is None
assert not m.biallelic('A','T') and not m.biallelic('C','G') and m.biallelic('A','C')
with tempfile.TemporaryDirectory() as temp:
    base=Path(temp);audit=base/'audit';audit.mkdir();dense=base/'Goodman282_AGPv4';dense.mkdir()
    rng=np.random.default_rng(27);target_ids=[f'T{i:03}' for i in range(80)];source_ids=[f'S{i:03}' for i in range(60)]
    m.write_table(audit/'goodman_identity_review.csv',[dict(target_id=s,phenotype_status='matched_name',identity_review_flag='direct_concordance_ge_095') for s in target_ids],['target_id','phenotype_status','identity_review_flag'])
    m.write_table(audit/'provisional_plant_height_sources.csv',[dict(ames_name=s,representative_library=s) for s in source_ids],['ames_name','representative_library'])
    m.write_table(audit/'source_identity_decisions.csv',[dict(ames_name=s,representative_library=s,decision='provisional_source_pass') for s in source_ids],['ames_name','representative_library','decision'])
    np.savez_compressed(audit/'target_fingerprint.npz',ids=target_ids,genotypes=rng.integers(0,3,size=(1000,80),dtype=np.int8))
    variants=[(p,'A','C') for p in range(10000,3000001,10000)]
    dg=rng.integers(0,3,size=(len(variants),80),dtype=np.int8)
    sg=rng.integers(0,3,size=(len(variants),60),dtype=np.int8);sg[rng.random(sg.shape)<.1]=-1
    raw=base/'dense.vcf';m.write_vcf(raw,target_ids,'1',3000000,variants,dg,range(len(variants)))
    with (dense/'hmp321_282_agpv4_chr1.vcf.zst').open('wb') as out:subprocess.run(['zstd','-c',str(raw)],stdout=out,check=True)
    raw=base/'source.vcf';m.write_vcf(raw,source_ids,'1',3000000,variants,sg,range(0,len(variants),2))
    with gzip.open(base/'ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz','wb') as out:out.write(raw.read_bytes())
    args=argparse.Namespace(action='pilot',concordance=audit,data_dir=base,seed=123,holdout=4,chromosome='1',start=1,end=3000000,buffer=1000000,
                            min_anchor_call_rate=.1,max_missing=.05,maf=.01,mask_fraction=.1,map=None,cm_per_mb=1.,ne=100000,threads=2,memory_gb=2)
    for action in ['pilot','ames']:
        args.action=action;out=base/action
        with contextlib.redirect_stdout(io.StringIO()):m.prepare(args,out)
        cfg=json.loads((out/'settings.json').read_text());truth=np.load(out/'hidden_truth.npz')
        meta=list(csv.DictReader((out/'hidden_sites.csv').open()));anchors=list(csv.DictReader((out/'anchor_alignment.csv').open()))
        assert cfg['compatible_anchor_variants']==150 and len(meta)>=(20 if action=='pilot' else 5)
        roles=list(csv.DictReader((out/'samples.csv').open()));ref={r['sample'] for r in roles if r['role']=='reference'};val={r['sample'] for r in roles if r['role']!='reference'}
        assert not ref & val
        if action=='pilot':
            assert len(ref)==76 and len(val)==4
            assert not {r['position'] for r in meta}&{r['position'] for r in anchors}
        else:
            assert cfg['target_reference_used'] and len(val)==60
            assert {r['position'] for r in meta}<={r['position'] for r in anchors}
            assert (out/'ames.observed.vcf').exists()
        # Fake perfect predictions validate scoring without invoking imputation.
        with gzip.open(out/'imputed.vcf.gz','wt') as f:
            m.header(f,list(truth['samples']),'1',3000000)
            for row,g in zip(meta,truth['dosage']):
                values=[f'{m.GT[x] if x>=0 else "0/0"}:{int(x) if x>=0 else 0}' for x in g]
                f.write('\t'.join(['1',row['position'],row['marker'],row['ref'],row['alt'],'.','PASS','.','GT:DS']+values)+'\n')
        with contextlib.redirect_stdout(io.StringIO()):m.score_saved_truth(out)
        score=json.loads((out/'accuracy_summary.json').read_text())
        assert score['hard_call_concordance']==1 and score['dosage_rmse']==0
    # Regression: 30 central anchors failed the former hard minimum of 40.
    args.action='ames';args.buffer=1200000
    sparse=base/'sparse_center'
    with contextlib.redirect_stdout(io.StringIO()):m.prepare(args,sparse)
    cfg=json.loads((sparse/'settings.json').read_text())
    assert cfg['central_compatible_anchor_variants']==30
    assert cfg['masked_anchor_variants']==5 and cfg['small_validation_holdout']
    hidden={r['position'] for r in csv.DictReader((sparse/'hidden_sites.csv').open())}
    def positions(path):
        return {line.split('\t')[1] for line in path.read_text().splitlines() if not line.startswith('#')}
    assert not hidden & positions(sparse/'target.masked.vcf')
    assert hidden <= positions(sparse/'ames.observed.vcf')
    assert m.masked_anchor_count(25,.1)==5
    assert m.masked_anchor_count(100,.1)==10
    assert m.masked_anchor_count(30,.49)==10
    try:m.masked_anchor_count(24,.1)
    except ValueError:pass
    else:raise AssertionError('Insufficient anchors should still stop')
    bad=base/'bad.map';bad.write_text('1 x 2 1\n1 y 1 3000000\n')
    try:m.validate_map(bad,'1',1,3000000)
    except ValueError:pass
    else:raise AssertionError('Decreasing map accepted')
print('Synthetic pilot/Ames preparation, holdout separation, allele swaps, map validation and perfect-score checks passed. No Beagle or real-data analysis ran.')
