"""Explicit phenotype-cohort guards, independent of imputation-reference roles."""
import hashlib
import json
from pathlib import Path


def checksum(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate_cohort(cohort):
    for key in ('train_ids', 'target_ids'):
        ids = cohort[key]
        if not ids or any(not isinstance(s, str) or not s.strip() for s in ids) or len(ids)!=len(set(ids)):
            raise ValueError('Invalid/duplicate cohort IDs: '+key)
    if set(cohort['train_ids']) & set(cohort['target_ids']):
        raise ValueError('Cohort train/test overlap')
    if cohort['trait'] not in ('P31','CL','BIO12','D13C','STOMATAL_DENSITY','STOMATAL_SIZE','RAFFINOSE_32C'):
        raise ValueError('Only audited P31, CL, BIO12, D13C, STOMATAL_DENSITY, STOMATAL_SIZE and RAFFINOSE_32C cohorts are supported')
    if cohort['trait'] in ('CL','BIO12','D13C','STOMATAL_DENSITY','STOMATAL_SIZE','RAFFINOSE_32C'):
        evaluated=cohort.get('evaluation_ids',[])
        if len(evaluated)<2 or len(evaluated)!=len(set(evaluated)) or not set(evaluated)<=set(cohort['target_ids']):
            raise ValueError('Invalid measured target subset')
    if cohort['trait']=='BIO12':
        groups=cohort.get('source_groups',{})
        folds=cohort.get('source_foldid',{})
        if set(groups)!=set(cohort['train_ids']) or set(folds)!=set(groups):
            raise ValueError('Rainfall geographic groups/folds do not match source IDs')
        if set(folds.values())!=set(range(1,6)):
            raise ValueError('Rainfall requires five geographic validation folds')
        for group in set(groups.values()):
            if len({folds[s] for s in groups if groups[s]==group})!=1:
                raise ValueError('Geographic group crosses validation folds')
    return cohort


def load_cohort(path):
    return validate_cohort(json.loads(Path(path).read_text()))


def source_cohort(cohort, fam_ids, reference_ids, imputed_ids, source_values):
    """Validate only IDs and SOURCE outcomes; never open the target label file."""
    validate_cohort(cohort)
    train = set(cohort['train_ids']); target = set(cohort['target_ids'])
    if not train <= set(fam_ids): raise ValueError('Cohort source IDs absent from original BED/FAM')
    if not target <= set(imputed_ids): raise ValueError('Cohort target IDs not already imputed')
    if target & set(reference_ids): raise ValueError('Phenotype target IDs occur in imputation reference')
    if set(source_values) != train: raise ValueError('Source phenotype IDs differ from frozen cohort')
    if checksum(cohort['source_phenotypes']) != cohort['source_sha256']:
        raise ValueError('Source phenotypes changed since cohort preparation')
    return train, target
