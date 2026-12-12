#!/usr/bin/env python3
"""Summarize cached identity audit; never refit, relabel or modify input genotypes."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path


def rows(path):
    with path.open() as f:return list(csv.DictReader(f))


def numeric(value):
    try:return math.isfinite(float(value))
    except (TypeError,ValueError):return False


def save(path, data, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--concordance',type=Path,required=True)
    args=p.parse_args();out=args.concordance
    decisions=rows(out/'source_identity_decisions.csv')
    phenotypes={r['phenotype_name']:r for r in rows(args.audit/'ames_phenotype_matches.csv')}
    goodman=rows(args.audit/'goodman_phenotype_matches.csv')
    controls=rows(out/'metadata_bridge_concordance.csv')
    direct=defaultdict(list)
    for r in controls:
        if 'DNASample' in r['evidence_fields'].split('|') and int(r['n_joint'])>=500 and int(r['n_chromosomes'])>=5:
            direct[r['target_vcf_id']].append(r)
    target_qc=[]
    for r in goodman:
        evidence=direct[r['vcf_sample_id']]
        best=max(evidence,key=lambda x:float(x['concordance'])) if evidence else None
        flag=('no_direct_name_control' if best is None else
              'review_low_direct_concordance' if float(best['concordance'])<0.90 else
              'review_intermediate_direct_concordance' if float(best['concordance'])<0.95 else
              'direct_concordance_ge_095')
        target_qc.append(dict(target_id=r['vcf_sample_id'],phenotype_status=r['status'],PH=r.get('PH',''),
                              best_direct_gbs_library=best['public_gbs_id'] if best else '',
                              n_joint=best['n_joint'] if best else '',n_chromosomes=best['n_chromosomes'] if best else '',
                              concordance=best['concordance'] if best else '',homozygous_concordance=best['homozygous_concordance'] if best else '',
                              identity_review_flag=flag))
    save(out/'goodman_identity_review.csv',target_qc,list(target_qc[0]))
    ph_decisions=[];candidate=[]
    for r in decisions:
        ph=phenotypes[r['ames_name']]
        if not numeric(ph['PH']):continue
        row=dict(**r,PH=ph['PH'],phenotype_row=ph['phenotype_row'],Z_Num=ph['Z_Num'])
        ph_decisions.append(row)
        if r['decision']=='provisional_source_pass':candidate.append(row)
    save(out/'plant_height_identity_decisions.csv',ph_decisions,list(ph_decisions[0]))
    save(out/'provisional_plant_height_sources.csv',candidate,list(ph_decisions[0]))
    assert len({r['representative_library'] for r in candidate})==len(candidate)
    assert all(r['representative_library'] and not r['target_candidates'] for r in candidate)
    report=dict(plant_height_source_decisions=dict(Counter(r['decision'] for r in ph_decisions)),
                provisional_PH_source_accessions=len(candidate),
                goodman_name_matched_PH=sum(r['phenotype_status']=='matched_name' and numeric(r['PH']) for r in target_qc),
                goodman_direct_control_flags=dict(Counter(r['identity_review_flag'] for r in target_qc)),
                note='No target is relabeled or automatically discarded. Target flags require review. Source list is provisional, not a final training cohort.')
    (out/'cohort_review_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
