"""Audit reciprocal Sorbi1-to-NCBIv3 SNP liftover before creating imputation inputs.

Uses official Ensembl chains and an NCBI checksum-verified FASTA. Does not change
the input VCF or run imputation. Ambiguous and colliding mappings are excluded.
"""
import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
from sorghum_assembly_audit import chromosome,download_reference

COMPLEMENT=str.maketrans('ACGT','TGCA')


def map_site(forward,reverse,c,pos):
    hits=forward.convert_coordinate(c,pos-1)
    if not hits:return None,'unmapped'
    if len(hits)!=1:return None,'multiple_forward_maps'
    nc,np,strand,score=hits[0]
    if chromosome(nc)!=c:return None,'chromosome_changed'
    back=reverse.convert_coordinate(nc,np)
    if len(back or [])!=1 or back[0][0]!=c or back[0][1]!=pos-1 or back[0][2]!=strand:
        return None,'not_unique_reciprocal'
    return (nc,np+1,strand),'mapped'


def load_fasta(path):
    sequences={};current=None;parts=[]
    def save():
        if current:sequences[current]=''.join(parts).upper()
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('>'):
                save();parts=[]
                m=re.search(r'chromosome\s+(\d+)(?:\D|$)',line,re.I)
                current=str(int(m[1])) if m and 1<=int(m[1])<=10 else None
            elif current:parts.append(line.strip())
        save()
    if len(sequences)!=10:raise ValueError('Expected ten nuclear chromosomes')
    return sequences


def main(a):
    sys.path.insert(0,str(a.dependencies.resolve()))
    from pyliftover import LiftOver
    if a.output.exists():raise FileExistsError('Use a fresh output directory')
    a.output.mkdir(parents=True)
    fasta,provenance=download_reference('GCF_000003195.3_Sorghum_bicolor_NCBIv3',a.references,True)
    genome=load_fasta(fasta)
    forward=LiftOver(str(a.chain));reverse=LiftOver(str(a.reverse_chain))
    rows=[];counts=Counter();target_counts=Counter();source_counts=Counter()
    with gzip.open(a.vcf,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            s=line.split('\t',8);c=chromosome(s[0]);pos=int(s[1]);ref,alt=s[3:5]
            counts['input_records']+=1
            if not c or len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt:
                counts['unsupported']+=1;continue
            source_counts[(c,pos)]+=1
            counts['biallelic_snps']+=1
            if pos<=len(genome[c]):
                base=genome[c][pos-1]
                if base in 'ACGT':
                    counts['unconverted_reference_acgt']+=1
                    counts['unconverted_either_allele_matches']+=base in (ref,alt)
            mapped,status=map_site(forward,reverse,c,pos)
            if mapped is None:counts[status]+=1;continue
            nc,np,strand=mapped
            if strand=='-':ref=ref.translate(COMPLEMENT);alt=alt.translate(COMPLEMENT)
            if np>len(genome[nc]):counts['outside_destination']+=1;continue
            base=genome[nc][np-1]
            if base not in 'ACGT':counts['destination_reference_non_acgt']+=1;continue
            counts['mapped_reference_acgt']+=1
            if base not in (ref,alt):counts['destination_neither_allele_matches']+=1;continue
            counts['mapped_either_allele_matches']+=1
            if {ref,alt} in ({'A','T'},{'C','G'}):counts['strand_ambiguous_excluded']+=1;continue
            target_counts[(nc,np)]+=1
            rows.append(dict(source_chromosome=c,source_position=pos,source_ref=s[3],source_alt=s[4],
                             chromosome='Chr'+nc.zfill(2),position=np,ref=base,
                             alt=alt if base==ref else ref,strand=strand,
                             swap_genotype_alleles=int(base==alt)))
    retained=[r for r in rows if source_counts[(r['source_chromosome'],r['source_position'])]==1
              and target_counts[(str(int(r['chromosome'][3:])),r['position'])]==1]
    retained.sort(key=lambda r:(r['chromosome'],r['position']))
    counts['collision_or_duplicate_records_excluded']=len(rows)-len(retained)
    counts['retained_unambiguous_reference_matched_snps']=len(retained)
    if retained:
        with gzip.open(a.output/'mapping.csv.gz','wt',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(retained[0]),lineterminator='\n');w.writeheader();w.writerows(retained)
    pre=counts['unconverted_either_allele_matches']/max(1,counts['unconverted_reference_acgt'])
    post=counts['mapped_either_allele_matches']/max(1,counts['mapped_reference_acgt'])
    report=dict(counts=dict(counts),unconverted_either_allele_match_rate=pre,
                lifted_either_allele_match_rate=post,
                coordinate_evidence_gate=bool(post>=.98 and post-pre>=.2 and len(retained)>=100000),
                genome_build='Sorghum_bicolor_NCBIv3',reference=provenance,
                chains=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                        for p in (a.chain,a.reverse_chain)],
                limitations=['Gate summarizes coordinate evidence, not imputation accuracy.',
                             'Genotype aliases/duplicates and anchor concordance remain to be checked.',
                             'No imputation or model fitting performed.'])
    (a.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vcf',type=Path,default=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data/Lasky2015/vcf/sorghum_lasky_allchrom2.vcf.gz'))
    p.add_argument('--chain',type=Path,default=Path('references/ensembl/Sorbi1_to_Sorghum_bicolor_NCBIv3.chain.gz'))
    p.add_argument('--reverse-chain',type=Path,default=Path('references/ensembl/Sorghum_bicolor_NCBIv3_to_Sorbi1.chain.gz'))
    p.add_argument('--references',type=Path,default=Path('references'))
    p.add_argument('--dependencies',type=Path,default=Path('python-deps'))
    p.add_argument('--output',type=Path,required=True)
    main(p.parse_args())
