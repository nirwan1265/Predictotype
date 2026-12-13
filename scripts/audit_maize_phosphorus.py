"""Read-only phenotype joins; no imputation, training or association analysis."""
import argparse
import csv
import hashlib
import json
import math
import re
from collections import defaultdict, Counter
from pathlib import Path
import openpyxl
from scipy.stats import pearsonr, spearmanr


def norm(x):
    return re.sub('[^A-Z0-9]', '', str(x).upper())


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def run(a):
    raw = list(openpyxl.load_workbook(a.phenotypes, read_only=True, data_only=True).active.values)
    assert raw[1][0] == 'Accession number' and raw[1][12] == 'P'
    by_id, by_name = defaultdict(list), defaultdict(list)
    for number, row in enumerate(raw[2:], 3):
        if row[0] is None or not isinstance(row[12], (int, float)) or not math.isfinite(row[12]):
            continue
        item = dict(ionome_accession=row[0], ionome_name=row[1], P=row[12], workbook_row=number)
        by_id[norm(row[0])].append(item); by_name[norm(row[1])].append(item)
    cohort = read(a.previous / 'inputs/phenotypes.csv')
    audit = []
    for r in cohort:
        source = r['role'] == 'source_train'
        matches = (by_id if source else by_name)[norm(r['accession'])]
        item = dict(sample=r['sample'], accession=r['accession'], role=r['role'], PH=r['PH'],
                    match_rule='normalized_accession' if source else 'normalized_inbred_name',
                    match_count=len(matches), status='matched_provisional' if len(matches)==1 else 'ambiguous' if matches else 'unmatched',
                    ionome_accession='', ionome_name='', P='', workbook_row='')
        if len(matches)==1:
            item.update(matches[0])
        audit.append(item)
    target_ids = {norm(r['ionome_accession']) for r in audit if r['role']=='target_test' and r['match_count']==1}
    target_names = {norm(r['ionome_name']) for r in audit if r['role']=='target_test' and r['match_count']==1}
    for r in audit:
        if r['role']=='source_train' and r['match_count']==1 and (norm(r['ionome_accession']) in target_ids or norm(r['ionome_name']) in target_names):
            r['status']='excluded_target_overlap'
    # Reject ambiguous phenotype accession reuse within either cohort.
    for role in ('source_train','target_test'):
        counts=Counter(norm(r['ionome_accession']) for r in audit if r['role']==role and r['status']=='matched_provisional')
        for r in audit:
            if r['role']==role and r['status']=='matched_provisional' and counts[norm(r['ionome_accession'])]>1:
                r['status']='ambiguous_reused_accession'
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.output/'sample_matches.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(audit[0]),lineterminator='\n');w.writeheader();w.writerows(audit)
    dta={r['sample']:float(r['DTA']) for r in read(a.dta/'phenotypes.csv')}
    correlations=[]
    for role in ('source_train','target_test'):
        for trait in ('PH','DTA'):
            rows=[r for r in audit if r['role']==role and r['status']=='matched_provisional' and (trait=='PH' or r['sample'] in dta)]
            x=[float(r['P']) for r in rows];y=[float(r['PH']) if trait=='PH' else dta[r['sample']] for r in rows]
            correlations.append(dict(panel=role,trait=trait,n=len(rows),pearson=float(pearsonr(x,y).statistic),spearman=float(spearmanr(x,y).statistic)))
    summary=dict(measured_rows=sum(map(len,by_id.values())),
        cohort_counts={role:dict(Counter(r['status'] for r in audit if r['role']==role)) for role in ('source_train','target_test')},
        correlations=correlations,source_url='https://doi.org/10.25387/g3.13644098',
        phenotype_sha256=hashlib.sha256(a.phenotypes.read_bytes()).hexdigest(),
        phenotype='Untransformed BLUP of grain phosphorus concentration',
        units='micrograms per gram, per paper',
        limitations=['Name normalization removes punctuation and case; matches remain provisional, no fuzzy aliases accepted.',
          'Subset of the existing PH identity-screened cohort; not all eligible phosphorus accessions.',
          'Both cohorts use phenotypes from the same study and BLUP analysis; not independent environments or independently estimated BLUPs.',
          'No genotype duplicate/kinship re-audit performed; previous identity limitations remain.',
          'Target genotypes are imputation reference: transductive design.'])
    (a.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    base=Path.home()/'Documents/Research/data/Maize/Ames_Goodman'
    p.add_argument('--phenotypes',type=Path,default=Path('docs/results/maize_phosphorus_audit/Wu2021_TableS1.xlsx'))
    p.add_argument('--previous',type=Path,default=base/'maize-regional-transfer-15498c727032')
    p.add_argument('--dta',type=Path,default=base/'maize-dta-regional-transfer-15498688458a5')
    p.add_argument('--output',type=Path,default=Path('docs/results/maize_phosphorus_audit'))
    run(p.parse_args())
