#!/usr/bin/env python3
"""Audit VCF-header / workbook identities only; no fitting, SNP QC or library merging.

Requires openpyxl and zstd. Outputs machine-readable CSV/JSON audit tables.
Conservative automatic matches remove only known panel decorations, ignore case,
and compare alphanumeric name keys. Ambiguous biological aliases remain unresolved.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from openpyxl import load_workbook


def label(value):
    if value is None:
        return ''
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value).strip()


def key(value):
    return re.sub(r'[^A-Z0-9]', '', label(value).upper())


def target_name(value):
    value = label(value)
    if value.startswith('282set_'):
        value = value[len('282set_'):]
    return re.sub(r'Goodman-Buckler$', '', value)


def samples(path):
    process = None
    if path.suffix == '.zst':
        process = subprocess.Popen(['zstd', '-dc', str(path)], stdout=subprocess.PIPE,
                                   stderr=subprocess.DEVNULL, text=True)
        stream = process.stdout
    else:
        stream = gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()
    try:
        for line in stream:
            if line.startswith('#CHROM\t'):
                names = line.rstrip('\r\n').split('\t')[9:]
                if not names or len(names) != len(set(names)):
                    raise ValueError(f'Empty or duplicate sample IDs: {path}')
                return names
        raise ValueError(f'No VCF sample header: {path}')
    finally:
        stream.close()
        if process:
            # Header-only read intentionally stops decompression early.
            process.terminate()
            process.wait()


def workbook_rows(path, sheet):
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        values = iter(workbook[sheet].values)
        header = next(values)
        return [dict(zip(header, row), worksheet_row=i)
                for i, row in enumerate(values, 2) if any(v is not None for v in row)]
    finally:
        workbook.close()


def finite(value):
    return isinstance(value, (float, int)) and not isinstance(value, bool) and math.isfinite(value)


def write_table(path, rows, fields):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=Path.home() / 'Documents/Research/data/Maize/Ames_Goodman')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    base = args.data_dir.resolve()
    output = args.output or base / ('sample-matching-' + datetime.now().strftime('%Y%m%d-%H%M%S'))
    output.mkdir(parents=True, exist_ok=False)
    source_path = base / 'ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz'
    pheno_path = base / 'Peiffer2014Genetics_blupPhenos20150325.xlsx'
    meta_path = base / 'AllZeaGBSv2.7_publicSamples_metadata20140411.xlsx'
    source_ids = samples(source_path)
    chromosome_rows = []
    targets = None
    for chrom in range(1, 11):
        path = base / 'Goodman282_AGPv4' / f'hmp321_282_agpv4_chr{chrom}.vcf.zst'
        if not path.exists():
            path = path.with_suffix('.gz')
        ids = samples(path)
        if targets is None:
            targets = ids
        same = ids == targets
        chromosome_rows.append(dict(chromosome=chrom, path=str(path), samples=len(ids),
                                    same_sample_order_as_chr1=same,
                                    sample_order_sha256=hashlib.sha256('\n'.join(ids).encode()).hexdigest()))
        if not same:
            raise ValueError(f'Chromosome {chrom} sample membership/order differs; stop before merging')
    phenotypes = workbook_rows(pheno_path, 'Sheet1')
    metadata = workbook_rows(meta_path, 'curated metadata')
    by_library = defaultdict(list)
    for row in metadata:
        by_library[label(row['LibraryPrepID'])].append(row)
    mapped = []
    for sample in source_ids:
        name, library = sample.rsplit(':', 1)
        matches = by_library[library]
        if len(matches) != 1 or key(name) != key(matches[0]['DNASample']):
            raise ValueError(f'Metadata identity not unique/concordant for {sample}')
        row = dict(matches[0], vcf_sample_id=sample)
        mapped.append(row)
    by_dna = defaultdict(list)
    for row in mapped:
        by_dna[key(row['DNASample'])].append(row)
    asso = [row for row in phenotypes if row['Panel'] == 'ASSO']
    ames = [row for row in phenotypes if row['Panel'] == 'AMES']
    traits = ['GDD_DTS', 'GDD_DTA', 'GDD_ASI', 'DTS', 'DTA', 'ASI', 'PH', 'EH', 'PH-EH', 'EHdivPH', 'PHdivDTR']
    asso_index = defaultdict(list)
    for row in asso:
        asso_index[key(row['Family_Inbred_Name'])].append(row)
    target_index = defaultdict(list)
    for sample in targets:
        target_index[key(target_name(sample))].append(sample)
    target_rows = []
    for sample in targets:
        name = target_name(sample)
        matches = asso_index.get(key(name), [])
        status = ('unmatched' if not matches else 'ambiguous_duplicate_phenotype' if len(matches) > 1
                  else 'ambiguous_genotype_name' if len(target_index[key(name)]) > 1 else 'matched_name')
        row = dict(vcf_sample_id=sample, cleaned_name=name, match_key=key(name), status=status,
                   phenotype_names='|'.join(label(r['Family_Inbred_Name']) for r in matches),
                   phenotype_rows='|'.join(str(r['worksheet_row']) for r in matches),
                   Z_Num='|'.join(label(r['Z_Num']) for r in matches),
                   match_rule='panel_prefix_suffix_then_case_and_punctuation' if matches else '')
        if status == 'matched_name':
            row.update({t: matches[0][t] for t in traits})
        target_rows.append(row)
    # Exclude candidate source overlaps with ALL Goodman phenotype names and all
    # dense target names, including currently unmatched targets, not only scored ones.
    exclusion_keys = set(asso_index) | set(target_index)
    source_rows, library_rows, overlap_rows = [], [], []
    ames_keys = Counter(key(row['Family_Inbred_Name']) for row in ames)
    for row in ames:
        name = label(row['Family_Inbred_Name'])
        matches = by_dna.get(key(name), [])
        evidence = []
        for m in matches:
            for field in ['DNASample', 'Pedigree']:
                if key(m[field]) and key(m[field]) in exclusion_keys:
                    evidence.append((m, field))
                    overlap_rows.append(dict(ames_name=name, vcf_sample_id=m['vcf_sample_id'],
                                             evidence_field=field, evidence_value=label(m[field]),
                                             metadata_row=m['worksheet_row'],
                                             matching_target_ids='|'.join(target_index.get(key(m[field]), [])),
                                             matching_goodman_phenotype_names='|'.join(label(r['Family_Inbred_Name']) for r in asso_index.get(key(m[field]), []))))
        status = ('unmatched_genotype' if not matches else 'duplicate_phenotype_name' if ames_keys[key(name)] > 1
                  else 'exclude_possible_goodman_overlap' if evidence else 'candidate_source')
        entry = dict(phenotype_name=name, phenotype_row=row['worksheet_row'], Z_Num=row['Z_Num'],
                     status=status, n_libraries=len(matches),
                     vcf_sample_ids='|'.join(m['vcf_sample_id'] for m in matches),
                     metadata_pedigrees='|'.join(sorted({label(m['Pedigree']) for m in matches})),
                     library_action='check_concordance_then_merge_or_choose_by_genotype_QC' if len(matches)>1 else 'single_library')
        entry.update({t: row[t] for t in traits})
        source_rows.append(entry)
        for m in matches:
            library_rows.append(dict(phenotype_name=name, status=status, vcf_sample_id=m['vcf_sample_id'],
                                     library_prep_id=m['LibraryPrepID'], DNASample=m['DNASample'], Pedigree=m['Pedigree'],
                                     project=m['Project'], seed_lot=m['SeedLot'], metadata_row=m['worksheet_row']))
    missing_pheno = [dict(phenotype_name=label(r['Family_Inbred_Name']), phenotype_row=r['worksheet_row'], Z_Num=r['Z_Num'])
                     for r in asso if key(r['Family_Inbred_Name']) not in target_index]
    # Suggestions are not automatic matches. These require provenance or genotype evidence.
    suggestions = [dict(vcf_sample_id='282set_ILLHy', proposed_phenotype='Hy', status='unverified_alias'),
                   dict(vcf_sample_id='282set_i1677a', proposed_phenotype='Il677a', status='unverified_possible_typo'),
                   dict(vcf_sample_id='282set_Yu796', proposed_phenotype='Yu796_NS', status='unverified_subline_alias')]
    bridge = []
    for sample in targets:
        k = key(target_name(sample))
        for m in mapped:
            fields = [f for f in ['DNASample', 'Pedigree'] if key(m[f]) == k]
            if fields:
                bridge.append(dict(target_vcf_id=sample, public_gbs_id=m['vcf_sample_id'],
                                   DNASample=m['DNASample'], Pedigree=m['Pedigree'],
                                   evidence_fields='|'.join(fields), metadata_row=m['worksheet_row']))
    table_specs = [
        ('goodman_phenotype_matches.csv', target_rows, ['vcf_sample_id','cleaned_name','match_key','status','phenotype_names','phenotype_rows','Z_Num','match_rule']+traits),
        ('ames_phenotype_matches.csv', source_rows, ['phenotype_name','phenotype_row','Z_Num','status','n_libraries','vcf_sample_ids','metadata_pedigrees','library_action']+traits),
        ('ames_library_matches.csv', library_rows, ['phenotype_name','status','vcf_sample_id','library_prep_id','DNASample','Pedigree','project','seed_lot','metadata_row']),
        ('source_overlap_exclusions.csv', overlap_rows, ['ames_name','vcf_sample_id','evidence_field','evidence_value','metadata_row','matching_target_ids','matching_goodman_phenotype_names']),
        ('goodman_unmatched_phenotypes.csv', missing_pheno, ['phenotype_name','phenotype_row','Z_Num']),
        ('unverified_alias_candidates.csv', suggestions, ['vcf_sample_id','proposed_phenotype','status']),
        ('goodman_public_gbs_bridge.csv', bridge, ['target_vcf_id','public_gbs_id','DNASample','Pedigree','evidence_fields','metadata_row']),
        ('chromosome_sample_order.csv', chromosome_rows, ['chromosome','path','samples','same_sample_order_as_chr1','sample_order_sha256']),
        ('duplicate_goodman_phenotypes.csv', [r for r in asso if len(asso_index[key(r['Family_Inbred_Name'])])>1], ['worksheet_row','Family_Inbred_Name','Z_Num','Entry_Num']+traits),
    ]
    for filename, rows, fields in table_specs:
        write_table(output/filename, rows, fields)
    trait_counts = []
    for trait in traits:
        trait_counts.append(dict(trait=trait,
            ames_observed=sum(finite(r[trait]) for r in source_rows),
            ames_matched_observed=sum(finite(r[trait]) and r['n_libraries']>0 for r in source_rows),
            ames_overlap_excluded_observed=sum(finite(r[trait]) and r['status']=='exclude_possible_goodman_overlap' for r in source_rows),
            ames_candidate_observed=sum(finite(r[trait]) and r['status']=='candidate_source' for r in source_rows),
            goodman_unambiguous_observed=sum(finite(r.get(trait)) and r['status']=='matched_name' for r in target_rows)))
    write_table(output/'trait_sample_counts.csv',trait_counts,list(trait_counts[0]))
    report = dict(public_gbs_samples=len(source_ids),metadata_library_matches=len(mapped),
                  goodman_samples=len(targets),all_chromosome_sample_orders_identical=True,
                  ames_phenotype_rows=len(ames),goodman_phenotype_rows=len(asso),
                  goodman_unique_phenotype_names=len(asso_index),
                  goodman_match_status=dict(Counter(r['status'] for r in target_rows)),
                  ames_match_status=dict(Counter(r['status'] for r in source_rows)),
                  candidate_ames_with_multiple_libraries=sum(r['status']=='candidate_source' and r['n_libraries']>1 for r in source_rows),
                  candidate_PH_ames_with_multiple_libraries=sum(r['status']=='candidate_source' and finite(r['PH']) and r['n_libraries']>1 for r in source_rows),
                  traits=trait_counts,
                  inputs=[dict(path=str(p),size_bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in [source_path,pheno_path,meta_path]],
                  limitations=['Name/metadata matching only; does not establish genotype identity or absence of aliases.',
                               'Pedigree whole-field matches trigger conservative source exclusion, not confirmed identity.',
                               'No fuzzy alias auto-matches; B73 duplicate phenotype rows are not averaged.',
                               'Repeated libraries have not been merged or selected; need concordance and call-rate QC.',
                               'Chromosome headers checked, not whole-genome REF/ALT or build concordance.',
                               'No modeling, GWAS, imputation or phenotype-workbook edits performed.',
                               'BLUP construction and shared trial/environment effects need review before external validation claims.'])
    (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Output:',output)
    print(json.dumps({k:v for k,v in report.items() if k not in ['inputs','limitations','traits']},indent=2))
    print('Plant height:',next(r for r in trait_counts if r['trait']=='PH'))

if __name__ == '__main__':
    main()
