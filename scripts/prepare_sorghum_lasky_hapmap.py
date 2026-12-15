"""Reconstruct a reference-checked NCBIv3 target BCF from original Lasky HapMaps.

The supplied converted VCFs failed genome-wide reference checks. This workflow
uses documented original Sorbi1 coordinates, reciprocal official chains and
reference-matched unambiguous SNPs. Original files are never modified.
"""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from sorghum_liftover_audit import load_fasta,map_site,COMPLEMENT
from sorghum_assembly_audit import download_reference

DNA={'A':'AA','C':'CC','G':'GG','T':'TT','R':'AG','Y':'CT','S':'CG','W':'AT','K':'GT','M':'AC'}


def call_table(ref,alt,strand):
    result={}
    for token,pair in list(DNA.items())+[(a+b,a+b) for a in 'ACGT' for b in 'ACGT']:
        if strand=='-':pair=pair.translate(COMPLEMENT)
        if set(pair)<={ref,alt}:result[token]=('0/0','0/1','1/1')[pair.count(alt)]
    return result


def main(a):
    if a.output.exists():raise FileExistsError('Use a fresh output directory')
    a.output.mkdir(parents=True)
    sys.path.insert(0,str(a.dependencies.resolve()))
    from pyliftover import LiftOver
    fasta,provenance=download_reference('GCF_000003195.3_Sorghum_bicolor_NCBIv3',a.references,True)
    genome=load_fasta(fasta)
    forward=LiftOver(str(a.chain));reverse=LiftOver(str(a.reverse_chain))
    target_ids=a.target_samples.read_text().splitlines()
    if not target_ids or len(target_ids)!=len(set(target_ids)):raise ValueError('Invalid target sample manifest')
    mappings={};source_counts=Counter();destination_counts=Counter();reports=[];sources=[]
    for c in range(1,11):
        path=a.hapmap_directory/f'sb_snpsDryad_sept2013_filter.c{c}.imp.hmp.txt'
        counts=Counter();digest=hashlib.sha256()
        with path.open('rb') as f:
            header=f.readline();digest.update(header);names=header.decode().rstrip().split('\t')[11:]
            if len(names)!=len(set(names)) or not set(target_ids)<=set(names):raise ValueError('HapMap sample mismatch')
            for line in f:
                digest.update(line);s=line.decode().split('\t',11);pos=int(s[3]);alleles=s[1].split('/')
                counts['input_records']+=1
                if s[2]!=str(c) or len(alleles)!=2 or len(set(alleles))!=2 or any(v not in 'ACGT' or len(v)!=1 for v in alleles):
                    counts['unsupported_alleles_or_chromosome']+=1;continue
                if s[4] not in ('+','NA'):counts['unsupported_source_strand']+=1;continue
                source_counts[(str(c),pos)]+=1
                mapped,status=map_site(forward,reverse,str(c),pos)
                if mapped is None:counts[status]+=1;continue
                nc,np,strand=mapped
                if np>len(genome[nc]):counts['outside_destination']+=1;continue
                if strand=='-':alleles=[v.translate(COMPLEMENT) for v in alleles]
                base=genome[nc][np-1]
                if base not in 'ACGT':counts['destination_non_acgt']+=1;continue
                counts['reference_checked_snps']+=1
                if base not in alleles:counts['reference_mismatch_excluded']+=1;continue
                counts['reference_allele_matches']+=1
                if set(alleles) in ({'A','T'},{'C','G'}):counts['strand_ambiguous_excluded']+=1;continue
                alt=next(v for v in alleles if v!=base)
                destination_counts[(nc,np)]+=1
                key=(str(c),pos,s[0])
                if key in mappings:raise ValueError('Duplicate source marker key')
                mappings[key]=dict(chromosome='Chr'+nc.zfill(2),position=np,ref=base,alt=alt,
                                   strand=strand,original_chromosome=str(c),original_position=pos,original_marker=s[0])
        sources.append(dict(path=str(path),bytes=path.stat().st_size,sha256=digest.hexdigest()))
        reports.append(dict(chromosome=c,**counts))
        print('Audited chromosome '+str(c)+' '+json.dumps(dict(counts)),flush=True)
    mappings={key:r for key,r in mappings.items() if source_counts[key[:2]]==1
              and destination_counts[(str(int(r['chromosome'][3:])),r['position'])]==1}
    rates={r['chromosome']:r['reference_allele_matches']/max(1,r['reference_checked_snps']) for r in reports}
    gate=bool(len(mappings)>=100000 and len(rates)==10 and min(rates.values())>=.90)
    report=dict(genome_build='Sorghum_bicolor_NCBIv3',target_samples=len(target_ids),
                coordinate_evidence_gate=gate,retained_snps=len(mappings),reference_match_rates=rates,
                chromosomes=reports,reference=provenance,sources=sources,
                chains=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in (a.chain,a.reverse_chain)],
                selection='Documented original Sorbi1 SNPs; unique reciprocal same-chromosome maps; destination reference allele present; no A/T or C/G; no source/destination coordinate collisions',
                gate_definition='All ten chromosomes must show >=90% pre-exclusion allele agreement with destination reference; every retained SNP must match the destination reference',
                limitations=['Coordinates supported by original-data provenance and reference agreement, not independently resequenced.',
                             'Original HapMap was previously imputed; calls are pseudo-truth.',
                             'Sample aliases, relatedness and cross-platform genotype concordance require further checks.',
                             'No imputation or phenotype models fitted.'])
    (a.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    if not gate:raise ValueError('Original HapMap/reference evidence gate did not pass; inspect chromosome reports')
    with gzip.open(a.output/'mapping.csv.gz','wt',newline='') as f:
        rows=[dict(source_chromosome=r['chromosome'],source_position=r['position'],source_ref=r['ref'],source_alt=r['alt'],
                   chromosome=r['chromosome'],position=r['position'],ref=r['ref'],alt=r['alt'],strand='+',
                   swap_genotype_alleles=0,original_chromosome=r['original_chromosome'],
                   original_position=r['original_position'],original_marker=r['original_marker'])
              for r in sorted(mappings.values(),key=lambda r:(r['chromosome'],r['position']))]
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    partial=a.output/'lasky.ncbi_v3.partial.bcf';final=a.output/'lasky.ncbi_v3.bcf'
    cmd=[str(a.bcftools),'sort','-m','2G','-Ob','-o',str(partial)]
    written=Counter()
    with (a.output/'bcftools_sort.log').open('w') as log:
        process=subprocess.Popen(cmd,stdin=subprocess.PIPE,stderr=log,text=True)
        try:
            f=process.stdin
            f.write('##fileformat=VCFv4.2\n##reference=GCF_000003195.3\n')
            for c in range(1,11):f.write(f'##contig=<ID=Chr{c:02d},length={len(genome[str(c)])}>\n')
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Original HapMap diploid calls; alleles oriented to reference">\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(target_ids)+'\n')
            for c in range(1,11):
                path=a.hapmap_directory/f'sb_snpsDryad_sept2013_filter.c{c}.imp.hmp.txt'
                with path.open() as inp:
                    h=next(inp).rstrip('\r\n').split('\t')[11:];lookup={s:i for i,s in enumerate(h)};indices=[lookup[s] for s in target_ids]
                    for line in inp:
                        s=line.rstrip('\r\n').split('\t');r=mappings.get((str(c),int(s[3]),s[0]))
                        if r is None:continue
                        table=call_table(r['ref'],r['alt'],r['strand'])
                        calls=[table.get(s[11+i].upper(),'./.') for i in indices]
                        written['missing_or_unsupported_calls']+=calls.count('./.')
                        written['variants']+=1
                        ident=f"{r['chromosome']}:{r['position']}:{r['ref']}:{r['alt']}"
                        f.write(f"{r['chromosome']}\t{r['position']}\t{ident}\t{r['ref']}\t{r['alt']}\t.\tPASS\t.\tGT\t"+'\t'.join(calls)+'\n')
                print('Reconstructed chromosome '+str(c),flush=True)
            f.close()
            if process.wait():raise RuntimeError('BCF sort failed; inspect log')
        except BaseException:
            process.kill();process.wait();raise
    if written['variants']!=len(mappings):raise ValueError('Written marker count mismatch')
    partial.rename(final)
    subprocess.run([str(a.bcftools),'index',str(final)],check=True)
    report.update(output_bcf=str(final.resolve()),written=dict(written),complete=True)
    (a.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(retained_snps=len(mappings),samples=len(target_ids),output=str(final)),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--hapmap-directory',type=Path,default=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data/Lasky2015/snpsLaskySciAdv_dryad'))
    p.add_argument('--target-samples',type=Path,default=Path('sorghum-lipids-work/audit-01/landrace_2_samples.txt'))
    p.add_argument('--chain',type=Path,default=Path('references/ensembl/Sorbi1_to_Sorghum_bicolor_NCBIv3.chain.gz'))
    p.add_argument('--reverse-chain',type=Path,default=Path('references/ensembl/Sorghum_bicolor_NCBIv3_to_Sorbi1.chain.gz'))
    p.add_argument('--references',type=Path,default=Path('references'));p.add_argument('--dependencies',type=Path,default=Path('python-deps'))
    p.add_argument('--bcftools',type=Path,default=Path('/usr/local/usrapps/maize/ntanduk/maize-impute/bin/bcftools'))
    p.add_argument('--output',type=Path,required=True)
    main(p.parse_args())
