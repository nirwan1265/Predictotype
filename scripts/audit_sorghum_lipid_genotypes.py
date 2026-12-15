"""Read VCF headers and a bounded SNP prefix before choosing imputation inputs.

This is not genome-build verification, genome-wide QC, imputation or fitting.
No input files or indices are modified. Requires only Python's standard library.
"""
import argparse
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data')


def accession_key(value):
    # Proposal only; never silently strip library suffixes or choose aliases.
    match = re.fullmatch(r'PI[ _-]*0*([0-9]+)', value.strip(), re.I)
    return 'PI' + str(int(match[1])) if match else value.strip()


def inspect(path, limit):
    opener = gzip.open if path.suffix == '.gz' else open
    metadata, samples, sites = [], None, {}
    counts = Counter()
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('##'):
                if line.lower().startswith(('##reference=', '##assembly=', '##contig=', '##source=', '##fileformat=')):
                    metadata.append(line.strip())
                continue
            if line.startswith('#CHROM'):
                samples = line.rstrip('\r\n').split('\t')[9:]
                if len(samples) != len(set(samples)):
                    raise ValueError('Duplicate VCF sample IDs: ' + str(path))
                continue
            if line.startswith('#'):
                continue
            if samples is None:
                raise ValueError('VCF has no #CHROM header: ' + str(path))
            s = line.rstrip('\r\n').split('\t')
            if len(s) != 9 + len(samples):
                raise ValueError('VCF column count differs from header: ' + str(path))
            counts['prefix_records'] += 1
            chrom, pos, ref, alt = s[0], int(s[1]), s[3], s[4]
            if len(ref) == len(alt) == 1 and ref in 'ACGT' and alt in 'ACGT' and ref != alt:
                key = (chrom, pos)
                if key in sites:
                    counts['prefix_duplicate_positions'] += 1
                    sites[key] = None
                else:
                    sites[key] = (ref, alt)
                counts['prefix_biallelic_snps'] += 1
            else:
                counts['prefix_unsupported_records'] += 1
            if counts['prefix_records'] >= limit:
                break
    if samples is None:
        raise ValueError('No sample header: ' + str(path))
    return dict(path=str(path),bytes=path.stat().st_size,n_samples=len(samples),
                header_evidence=metadata,prefix_counts=dict(counts)), samples, sites


def main(a):
    if a.limit < 1:
        raise ValueError('Prefix limit must be positive')
    if a.output.exists():
        raise FileExistsError('Use a fresh output directory')
    a.output.mkdir(parents=True)
    sap = a.sap.expanduser()
    reports, sample_sets, site_sets = {}, {}, {}
    inputs = [('sap', sap)] + [('landrace_' + str(i+1), p.expanduser()) for i,p in enumerate(a.landrace)]
    for label,path in inputs:
        reports[label], sample_sets[label], site_sets[label] = inspect(path,a.limit)
        (a.output / f'{label}_samples.txt').write_text('\n'.join(sample_sets[label])+'\n')
    for label in reports:
        if label == 'sap':
            continue
        shared = set(sample_sets['sap']) & set(sample_sets[label])
        counts = Counter()
        for key in site_sets['sap'].keys() & site_sets[label].keys():
            x,y = site_sets['sap'][key],site_sets[label][key]
            if x is None or y is None:
                counts['duplicate_position_excluded'] += 1
            elif x == y:
                counts['exact_ref_alt'] += 1
            elif set(x) == set(y):
                counts['ref_alt_swapped'] += 1
            else:
                counts['allele_mismatch'] += 1
        reports[label]['exact_sample_overlap_with_sap'] = len(shared)
        reports[label]['prefix_coordinate_comparison'] = dict(counts)
        (a.output/f'{label}_shared_sap_ids.txt').write_text('\n'.join(sorted(shared))+'\n')
    matching=[]
    for condition in ('CTL','LIN'):
        with (a.phenotypes/f'{condition}_matched_class_sums.csv').open(newline='') as f:
            names=[r['sample'] for r in csv.DictReader(f)]
        for name in names:
            exact=[s for s in sample_sets['sap'] if s==name]
            proposals=[s for s in sample_sets['sap'] if accession_key(s)==accession_key(name)]
            matching.append(dict(condition=condition,phenotype_sample=name,exact_matches=len(exact),
                                 proposed_normalized_matches=len(proposals),
                                 proposed_vcf_ids=';'.join(proposals),
                                 status='exact' if len(exact)==1 else 'review_required'))
    with (a.output/'sap_phenotype_matching.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(matching[0]),lineterminator='\n');w.writeheader();w.writerows(matching)
    summary=dict(files=reports,matching_counts={t:dict(Counter(r['status'] for r in matching if r['condition']==t))
                                               for t in ('CTL','LIN')},
                 sap_file_inventory=[dict(name=p.name,bytes=p.stat().st_size)
                                     for p in sorted(sap.parent.glob('SAP_bialleles_MAF_0.05*.vcf.gz'))],
                 analysis_run=False,
                 limitations=['Header assembly claims require independent coordinate/reference confirmation.',
                              'Prefix comparisons are local feasibility checks, not whole-genome coverage estimates.',
                              'Only identical chromosome labels are compared; no renaming, strand flips or allele recoding performed.',
                              'Exact sample overlap does not exclude aliases, genotype duplicates or relatives.',
                              'Input-file selection, dense-reference suitability and imputation direction remain undecided.'])
    (a.output/'audit.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(dict(output=str(a.output),samples={k:len(v) for k,v in sample_sets.items()},
                          matching=summary['matching_counts'],analysis_run=False),indent=2))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sap',type=Path,default=ROOT/'SAP/SAP_bialleles_MAF_0.05.vcf.gz')
    p.add_argument('--landrace',type=Path,nargs='+',default=[ROOT/'Lasky2015/vcf/sorghum_lasky_allchrom.vcf.gz',
                                                          ROOT/'Lasky2015/vcf/sorghum_lasky_allchrom2.vcf.gz'])
    p.add_argument('--phenotypes',type=Path,default=Path('sorghum-lipids-inputs'))
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--limit',type=int,default=5000)
    main(p.parse_args())
