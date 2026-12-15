"""Diagnose coordinate offsets against reference bases; never rewrites variants."""
import argparse
import gzip
import json
import sys
from collections import Counter
from pathlib import Path
from sorghum_liftover_audit import load_fasta,map_site


def main(a):
    sys.path.insert(0,str(a.dependencies.resolve()))
    from pyliftover import LiftOver
    genome=load_fasta(a.reference)
    shifts={delta:Counter() for delta in range(-3,4)}
    first={}
    with gzip.open(a.vcf,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            s=line.split('\t',8);c=s[0];pos=int(s[1]);ref,alt=s[3:5]
            if c not in genome or len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT':continue
            for d,r in shifts.items():
                p=pos+d
                if 1<=p<=len(genome[c]) and genome[c][p-1] in 'ACGT':
                    r['n']+=1;r['either_matches']+=genome[c][p-1] in (ref,alt)
            if c=='1':first[pos]=(ref,alt)
    lo=LiftOver(str(a.chain));reverse=LiftOver(str(a.reverse_chain));original=Counter();examples=[]
    with a.hapmap.open() as f:
        header=next(f).rstrip().split('\t')
        for line in f:
            s=line.split('\t',11);pos=int(s[3]);alleles=s[1].split('/')
            if len(alleles)!=2 or any(len(v)!=1 or v not in 'ACGT' for v in alleles):continue
            mapped,status=map_site(lo,reverse,s[2],pos)
            if mapped is None:continue
            c,p,strand=mapped
            if strand=='-':alleles=[v.translate(str.maketrans('ACGT','TGCA')) for v in alleles]
            if c=='1' and p<=len(genome[c]):
                base=genome[c][p-1]
                if base in 'ACGT':original['n']+=1;original['either_matches']+=base in alleles
                if len(examples)<10:examples.append(dict(original=pos,lifted=p,alleles=alleles,reference_base=base,vcf_alleles=first.get(p)))
    result=dict(shift_evidence={str(d):dict(r,match_rate=r['either_matches']/max(1,r['n'])) for d,r in shifts.items()},
                original_hapmap=dict(original,match_rate=original['either_matches']/max(1,original['n'])),examples=examples,
                interpretation='Diagnostic only. A favorable offset does not authorize a global coordinate shift.')
    a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vcf',type=Path,default=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data/Lasky2015/vcf/sorghum_lasky_allchrom2.vcf.gz'))
    p.add_argument('--reference',type=Path,default=Path('references/GCF_000003195.3_Sorghum_bicolor_NCBIv3/GCF_000003195.3_Sorghum_bicolor_NCBIv3_genomic.fna.gz'))
    p.add_argument('--hapmap',type=Path,default=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data/Lasky2015/snpsLaskySciAdv_dryad/sb_snpsDryad_sept2013_filter.c1.imp.hmp.txt'))
    p.add_argument('--chain',type=Path,default=Path('references/ensembl/Sorbi1_to_Sorghum_bicolor_NCBIv3.chain.gz'))
    p.add_argument('--reverse-chain',type=Path,default=Path('references/ensembl/Sorghum_bicolor_NCBIv3_to_Sorbi1.chain.gz'))
    p.add_argument('--dependencies',type=Path,default=Path('python-deps'))
    p.add_argument('--output',type=Path,required=True)
    main(p.parse_args())
