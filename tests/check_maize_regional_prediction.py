"""Synthetic export tests only; no real data, R models or imputation."""
import contextlib,csv,gzip,io,json
from pathlib import Path
import sys,tempfile
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import prepare_maize_regional_prediction as m
with tempfile.TemporaryDirectory() as tmp:
    base=Path(tmp);imp=base/'imputation';audit=base/'audit';con=base/'concordance'
    for p in [imp,audit,con]:p.mkdir()
    (imp/'settings.json').write_text(json.dumps(dict(mode='ames',target_reference_used=True,chromosome='1',start=1,end=5000)))
    source=[dict(ames_name='A',representative_library='A:1',PH=100),dict(ames_name='B',representative_library='B:1',PH=130)]
    m.table(con/'provisional_plant_height_sources.csv',source,['ames_name','representative_library','PH'])
    m.table(con/'source_identity_decisions.csv',[dict(**r,decision='provisional_source_pass') for r in source],['ames_name','representative_library','PH','decision'])
    m.table(con/'goodman_identity_review.csv',[dict(target_id=s,phenotype_status='matched_name',identity_review_flag='direct_concordance_ge_095') for s in ['G1','G2']],['target_id','phenotype_status','identity_review_flag'])
    target=[dict(vcf_sample_id=s,status='matched_name',phenotype_names=s,PH=150+i) for i,s in enumerate(['G1','G2'])]
    m.table(audit/'goodman_phenotype_matches.csv',target,['vcf_sample_id','status','phenotype_names','PH'])
    h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
    (imp/'reference.unphased.vcf').write_text(h+'G2\tG1\n1\t10\tx\tC\tA\t.\tPASS\t.\tGT\t./.\t0/0\n1\t20\ty\tG\tT\t.\tPASS\t.\tGT\t0/0\t1/1\n1\t30\tz\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\n')
    with gzip.open(imp/'ames.imputed.vcf.gz','wt') as f:
        f.write(h+'B:1\tA:1\n1\t10\tx\tA\tC\t.\tPASS\tDR2=0.9\tGT:DS\t0/0:0.25\t0/1:1.2\n1\t20\ty\tG\tT\t.\tPASS\tDR2=0.2\tGT:DS\t0/0:0\t1/1:2\n1\t30\tz\tA\tG\t.\tPASS\tDR2=0.99\tGT:DS\t0/0:0\t1/1:2\n')
    out=base/'export'
    with contextlib.redirect_stdout(io.StringIO()):m.prepare(imp,audit,con,out,.8)
    with (out/'genotypes.tsv').open() as f:gen=list(csv.reader(f,delimiter='\t'))
    assert [r[0] for r in gen[1:]]==['B:1','A:1','G2','G1']
    assert gen[1][1]=='0.25' and gen[3][1]=='NA' and gen[4][1]=='2'
    assert len(gen[0])==3
    phen=m.rows(out/'phenotypes.csv');assert [float(r['PH']) for r in phen]==[130,100,151,150]
    cfg=json.loads((out/'export_complete.json').read_text());assert cfg['variants_before_dr2']==3 and cfg['variants_after_dr2']==2
    target[0]['status']='ambiguous_duplicate_phenotype'
    m.table(audit/'goodman_phenotype_matches.csv',target,['vcf_sample_id','status','phenotype_names','PH'])
    try:m.prepare(imp,audit,con,base/'bad',.8)
    except ValueError as e:assert 'Ambiguous' in str(e)
    else:raise AssertionError('Ambiguous target phenotype accepted')
print('Synthetic export checks passed: DS, REF/ALT reversal, missingness, sample/phenotype order, DR2 filter and ambiguous-target rejection. No models fitted.')
