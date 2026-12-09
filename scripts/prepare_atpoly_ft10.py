"""Prepare a marker-spaced FT10 subset without fitting models.
Reads the downloaded archive in place; writes small input tables outside Git.
"""
import argparse
import csv
import json
import math
import tarfile
from pathlib import Path


def prepare(archive, output, marker_count):
    if output.exists():
        raise ValueError('Output already exists; choose a new directory or reuse its prepared files.')
    with tarfile.open(archive, 'r:gz') as tar:
        def member(name):
            matches = [m for m in tar.getmembers() if Path(m.name).name == name and m.isfile()]
            if len(matches) != 1:
                raise ValueError('Expected exactly one ' + name)
            return matches[0]
        markers = [line.decode().split() for line in tar.extractfile(member('genotype.map'))]
        if any(len(m) != 4 for m in markers):
            raise ValueError('Invalid PLINK map')
        if len({m[1] for m in markers}) != len(markers):
            raise ValueError('Duplicate marker IDs')
        order = sorted(range(len(markers)), key=lambda j: (int(markers[j][0].removeprefix('Chr')), int(markers[j][3])))
        if not 2 <= marker_count <= len(order):
            raise ValueError('marker-count must be between 2 and the number of mapped SNPs')
        # Fixed marker-index spacing, before reading genotypes or phenotypes.
        chosen = [order[round(k*(len(order)-1)/(marker_count-1))] for k in range(marker_count)]
        f = tar.extractfile(member('phenotypes.pheno'))
        header = f.readline().decode().split(); col = header.index('FT10')
        phenotypes = {}
        for line in f:
            r = line.decode().split()
            if len(r) != len(header):
                raise ValueError('Malformed phenotype row')
            v = float(r[col])
            if math.isfinite(v) and v != -9:
                if r[1] in phenotypes:
                    raise ValueError('Duplicate phenotype ID')
                phenotypes[r[1]] = v
        pairs = {}; alleles = [set() for _ in chosen]; seen = set()
        for line in tar.extractfile(member('genotype.ped')):
            r = line.decode().split(); sid = r[1]
            if len(r) != 6+2*len(markers) or sid in seen:
                raise ValueError('Malformed PED or duplicate sample ID')
            seen.add(sid)
            z = [(r[6+2*j], r[7+2*j]) for j in chosen]
            for k,(a,b) in enumerate(z):
                for base in (a,b):
                    if base not in ('0','A','C','G','T'):
                        raise ValueError('Unsupported allele: '+base)
                    if base != '0':
                        alleles[k].add(base)
            if sid in phenotypes:
                pairs[sid] = z
        if set(phenotypes)-set(pairs):
            raise ValueError('Observed phenotype IDs missing from genotypes')
        if any(len(a)>2 for a in alleles):
            raise ValueError('Multiallelic markers require explicit handling')
        counted = [sorted(a)[-1] if a else '' for a in alleles]
        output.mkdir(parents=True)
        with (output/'genotypes.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(['sample']+[markers[j][1] for j in chosen])
            for sid,z in pairs.items():
                w.writerow([sid]+['NA' if '0' in ab else sum(x==counted[k] for x in ab) for k,ab in enumerate(z)])
        with (output/'phenotypes.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','FT10'])
            w.writerows((sid,phenotypes[sid]) for sid in pairs)
        with (output/'map.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['marker','chromosome','position','counted_allele'])
            w.writerows((markers[j][1],markers[j][0].removeprefix('Chr'),int(markers[j][3]),counted[k]) for k,j in enumerate(chosen))
        (output/'import.json').write_text(json.dumps(dict(archive=str(archive.resolve()),trait='FT10',
            genotype_samples=len(seen),observed_samples=len(pairs),available_markers=len(markers),
            selected_markers=len(chosen),selection='Even spacing by sorted marker index, independent of phenotype values',
            encoding='dosage012; counts lexically last observed allele; not reference orientation',
            missing='PLINK allele 0, including partially missing pairs, becomes NA'),indent=2))
        print(f'Prepared {len(pairs)} samples x {len(chosen)} markers in {output}. No models fitted.')

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,default=Path.home()/'Downloads/AtPolyDB_call_method_75_Horton2012.tar.gz')
    parser.add_argument('--output',type=Path,default=Path.home()/'Downloads/predictotype-atpoly-ft10-10k')
    parser.add_argument('--markers',type=int,default=10000)
    args=parser.parse_args();prepare(args.archive,args.output,args.markers)
