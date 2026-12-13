"""Audit source/target compatibility before reference imputation; no model fitting.
Uses Python standard library. Reads the full AtPoly PED once, keeping allele sets
only for the 194 observed FT10 targets. No genotypes are imputed or harmonized.
Coordinate matches remain provisional until genome builds/strand are verified.
"""
import argparse
import csv
import gzip
import json
import math
import tarfile
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

BASE = Path.home() / 'Documents/Research/data/Arabidopsis/1001_Genomes_Data'


def write_csv(path, fields, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def chrom(value):
    return value.lower().removeprefix('chr')


def audit(archive, data_dir, output):
    if output.exists():
        raise ValueError('Choose a new output directory; existing reports are not overwritten.')
    with tarfile.open(archive, 'r:gz') as tar:
        def member(name):
            found = [m for m in tar.getmembers() if Path(m.name).name == name and m.isfile()]
            if len(found) != 1:
                raise ValueError('Expected one ' + name)
            return found[0]
        markers = []
        for line in tar.extractfile(member('genotype.map')):
            c, name, cm, pos = line.decode().split()
            markers.append((chrom(c), int(pos), name))
        if len({m[2] for m in markers}) != len(markers):
            raise ValueError('Duplicate target marker IDs.')
        phenotype = tar.extractfile(member('phenotypes.pheno'))
        header = phenotype.readline().decode().split()
        col = header.index('FT10')
        targets = {}
        for line in phenotype:
            row = line.decode().split()
            value = float(row[col])
            if math.isfinite(value) and value != -9:
                if row[1] in targets:
                    raise ValueError('Duplicate FT10 accession.')
                targets[row[1]] = value
        alleles = [set() for _ in markers]
        missing = [0] * len(markers)
        heterozygous = [0] * len(markers)
        seen = set()
        print(f'Reading full AtPoly PED for {len(targets)} FT10 accessions...', flush=True)
        for line in tar.extractfile(member('genotype.ped')):
            # Split at most six times first: avoid tokenizing all non-target genotypes.
            prefix = line.decode().split(maxsplit=6)
            sid = prefix[1]
            if sid in seen:
                raise ValueError('Duplicate PED accession: ' + sid)
            seen.add(sid)
            if sid not in targets:
                continue
            calls = prefix[6].split()
            if len(calls) != 2 * len(markers):
                raise ValueError('Malformed PED genotype row: ' + sid)
            for j in range(len(markers)):
                a, b = calls[2*j:2*j+2]
                if a not in 'ACGT0' or b not in 'ACGT0' or len(a)!=1 or len(b)!=1:
                    raise ValueError('Unsupported nucleotide allele.')
                alleles[j].update(x for x in (a,b) if x != '0')
                if '0' in (a,b):
                    missing[j] += 1
                elif a != b:
                    heterozygous[j] += 1
        if set(targets) - seen:
            raise ValueError('Target phenotype IDs missing from PED.')
    positions = {(c,p) for c,p,_ in markers}
    target_counts = Counter((c,p) for c,p,_ in markers)
    reference = defaultdict(list)
    reference_markers = 0
    with (data_dir/'arabidopsis_1001.bim').open() as f:
        for line in f:
            c, name, cm, pos, a1, a2 = line.split()
            reference_markers += 1
            key = (chrom(c),int(pos))
            if key in positions:
                reference[key].append((name,a1,a2))
    fam = [line.split() for line in (data_dir/'arabidopsis_1001.fam').open()]
    if len({r[1] for r in fam}) != len(fam):
        raise ValueError('Duplicate reference IID.')
    overlap = set(targets) & {r[1] for r in fam}
    complement = str.maketrans('ACGT','TGCA')
    rows = []
    windows = defaultdict(Counter)
    for j,(c,p,name) in enumerate(markers):
        matches = reference.get((c,p),[])
        observed = alleles[j]
        status = 'no_coordinate_match'
        ref_name = a1 = a2 = ''
        if target_counts[(c,p)] != 1 or len(matches)>1:
            status = 'duplicate_position'
        elif matches:
            ref_name,a1,a2 = matches[0]
            pair = {a1,a2}
            if len(pair)!=2 or not pair <= set('ACGT') or len(observed)>2:
                status = 'unsupported_alleles'
            elif not observed:
                status = 'all_target_calls_missing'
            elif pair in ({'A','T'},{'C','G'}):
                status = 'strand_ambiguous' if observed <= pair else 'allele_mismatch'
            elif observed <= pair:
                status = 'direct_candidate'
            elif {a.translate(complement) for a in observed} <= pair:
                status = 'complement_candidate'
            else:
                status = 'allele_mismatch'
        window = (c,(p-1)//50000*50000+1)
        windows[window]['target_markers'] += 1
        windows[window][status] += 1
        rows.append(dict(chromosome=c,position=p,target_marker=name,
            reference_marker=ref_name,reference_A1=a1,reference_A2=a2,
            target_observed_alleles='/'.join(sorted(observed)),status=status,
            target_missing_calls=missing[j],target_heterozygous_calls=heterozygous[j]))
    output.mkdir(parents=True)
    write_csv(output/'marker_compatibility.csv',list(rows[0]),rows)
    write_csv(output/'target_FT10.csv',['sample','FT10'],
        [dict(sample=s,FT10=v) for s,v in sorted(targets.items())])
    write_csv(output/'excluded_reference_accessions.csv',['sample'],
        [dict(sample=s) for s in sorted(overlap)])
    # Candidate keep list excludes ALL target accessions, even those with no source phenotype.
    with (output/'reference_without_targets.keep').open('w') as f:
        for r in fam:
            if r[1] not in targets:
                f.write(f'{r[0]}\t{r[1]}\n')
    statuses = sorted({r['status'] for r in rows})
    window_rows = []
    for (c,start),counts in sorted(windows.items(), key=lambda x:(int(x[0][0]),x[0][1])):
        window_rows.append(dict(chromosome=c,start=start,end=start+49999,
            target_markers=counts['target_markers'],**{s:counts[s] for s in statuses}))
    write_csv(output/'target_covered_50kb_windows.csv',
        ['chromosome','start','end','target_markers']+statuses,window_rows)
    header = []
    with gzip.open(data_dir/'arabidopsis_1001.vcf.gz','rt') as f:
        for line in f:
            if not line.startswith('##'):
                break
            header.append(line.rstrip())
    (output/'reference_vcf_metadata.txt').write_text('\n'.join(header)+'\n')
    summary = dict(target_accessions=len(targets),reference_accessions=len(fam),
        excluded_overlapping_ids=len(overlap),reference_after_id_exclusion=len(fam)-len(overlap),
        target_markers=len(markers),reference_markers=reference_markers,
        marker_status_counts=dict(Counter(r['status'] for r in rows)),
        missing_target_calls=sum(missing),heterozygous_target_calls=sum(heterozygous),
        total_target_calls=len(markers)*len(targets),
        source_archive=str(archive.resolve()),reference_directory=str(data_dir.resolve()),
        limitations=['Coordinate matches are provisional: verify both genome builds.',
          'No strand flips performed; ambiguous sites require evidence or exclusion.',
          'A1/A2 are counted alleles, not verified genomic REF/ALT.',
          'ID exclusion does not establish absence of aliases or genotype duplicates.',
          'Window table includes target-covered windows only, not empty genomic windows.',
          'VCF phasing and dense-reference QC have not been validated.'])
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    print('Saved audit to',output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,default=Path.home()/'Downloads/AtPolyDB_call_method_75_Horton2012.tar.gz')
    parser.add_argument('--data-dir',type=Path,default=BASE)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    out = args.output or args.data_dir/('imputation-audit-'+datetime.now().strftime('%Y%m%d-%H%M%S'))
    audit(args.archive,args.data_dir,out)
