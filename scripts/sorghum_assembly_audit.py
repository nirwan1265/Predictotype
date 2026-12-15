"""Check Lasky coordinate/allele evidence against official reference assemblies.

Reads both compressed target VCFs fully, but only a bounded SAP prefix. Downloads
public reference FASTAs with NCBI checksum verification. No imputation is run.
"""
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

DATA=Path('/rsstu/users/r/rrellan/DOE_CAREER/SorghumGEA/data')
ASSEMBLIES=('GCF_000003195.3_Sorghum_bicolor_NCBIv3','GCF_000003195.1_Sorbi1')


def chromosome(value):
    m=re.fullmatch(r'(?:chr)?0*([1-9]|10)',value,re.I)
    return str(int(m[1])) if m else None


def download_reference(name,directory,offline=False):
    folder=directory/name;folder.mkdir(parents=True,exist_ok=True)
    url='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/195/'+name+'/'
    manifest=folder/'md5checksums.txt'
    if not manifest.exists():
        if offline:raise FileNotFoundError('Stage reference checksum on the login node: '+str(manifest))
        subprocess.run(['curl','--fail','-L','--retry','2','--max-time','120',url+'md5checksums.txt','-o',str(manifest)],check=True)
    filename=name+'_genomic.fna.gz'
    matches=[line.split()[0] for line in manifest.read_text().splitlines() if line.split()[-1]=='./'+filename]
    if len(matches)!=1:raise ValueError('Reference checksum not found')
    target=folder/filename
    if not target.exists():
        if offline:raise FileNotFoundError('Stage reference FASTA on the login node: '+str(target))
        partial=Path(str(target)+'.partial')
        subprocess.run(['curl','--fail','-L','--retry','2','--max-time','1800',url+filename,'-o',str(partial)],check=True)
        partial.rename(target)
    h=hashlib.md5()
    with target.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    if h.hexdigest()!=matches[0]:raise ValueError('Reference checksum mismatch')
    return target,dict(url=url+filename,md5=h.hexdigest(),bytes=target.stat().st_size)


def scan_vcf(path,limit=None):
    stats=Counter();maxima={};sites={};samples=None;digest=hashlib.sha256();body=hashlib.sha256();header=[]
    with gzip.open(path,'rb') as f:
        for line in f:
            digest.update(line)
            if line.startswith(b'##'):
                if line.lower().startswith((b'##reference',b'##contig',b'##assembly')):header.append(line.decode().strip())
                continue
            if line.startswith(b'#CHROM'):
                samples=line.decode().rstrip().split('\t')[9:];continue
            if line.startswith(b'#'):continue
            body.update(line)
            s=line.split(b'\t',8);c=chromosome(s[0].decode());pos=int(s[1]);ref=s[3].decode();alt=s[4].decode()
            stats['records']+=1
            if c:
                maxima[c]=max(pos,maxima.get(c,0))
                if len(ref)==len(alt)==1 and ref in 'ACGT' and alt in 'ACGT' and ref!=alt:
                    key=(c,pos)
                    if key in sites:sites[key]=None;stats['duplicate_positions']+=1
                    else:sites[key]=(ref,alt)
                    stats['biallelic_snps']+=1
                    if {ref,alt} in ({'A','T'},{'C','G'}):stats['strand_ambiguous_snps']+=1
            if limit and stats['records']>=limit:break
    if samples is None or len(samples)!=len(set(samples)):raise ValueError('Missing/duplicate sample header')
    return sites,samples,dict(path=str(path),counts=dict(stats),maximum_position=maxima,
                              uncompressed_sha256=digest.hexdigest(),variant_body_sha256=body.hexdigest(),
                              header_evidence=header,n_samples=len(samples))


def reference_checks(fasta,panels):
    results={name:Counter() for name in panels};lengths={};headers={};current=None;offset=0
    # Reference lines are short. Sorted variant pointers avoid loading chromosome strings.
    by_chrom={name:{} for name in panels}
    for name,sites in panels.items():
        for (c,pos),alleles in sites.items():
            if alleles is not None:by_chrom[name].setdefault(c,[]).append((pos,alleles))
        for values in by_chrom[name].values():values.sort()
    pointers={name:0 for name in panels}
    with gzip.open(fasta,'rt') as f:
        for line in f:
            if line.startswith('>'):
                if current:lengths[current]=offset
                m=re.search(r'chromosome\s+(\d+)(?:\D|$)',line,re.I)
                current=str(int(m[1])) if m and 1<=int(m[1])<=10 else None
                if current:headers[current]=line.strip()
                offset=0;pointers={name:0 for name in panels};continue
            seq=line.strip().upper();end=offset+len(seq)
            if current:
                for name in panels:
                    values=by_chrom[name].get(current,[]);i=pointers[name]
                    while i<len(values) and values[i][0]<=end:
                        pos,(ref,alt)=values[i]
                        if pos>offset:
                            base=seq[pos-offset-1];r=results[name];r['evaluated']+=1
                            if base in 'ACGT':
                                r['reference_acgt']+=1
                                r['ref_matches']+=base==ref;r['alt_matches']+=base==alt
                                r['neither_allele_matches']+=base not in (ref,alt)
                            else:r['reference_non_acgt']+=1
                        i+=1
                    pointers[name]=i
            offset=end
        if current:lengths[current]=offset
    if len(lengths)!=10:raise ValueError('Expected ten numbered nuclear chromosomes in reference')
    for name,sites in panels.items():
        results[name]['outside_reference']=sum(pos>lengths.get(c,0) for c,pos in sites)
    return dict(chromosome_lengths=lengths,chromosome_headers=headers,
                panels={name:dict(r,ref_match_rate=r['ref_matches']/r['reference_acgt'] if r['reference_acgt'] else None,
                                 either_allele_match_rate=(r['ref_matches']+r['alt_matches'])/r['reference_acgt'] if r['reference_acgt'] else None)
                        for name,r in results.items()})


def main(a):
    a.output.mkdir(parents=True,exist_ok=False)
    panels={};reports={};samples={}
    for name,path,limit in [('sap',a.sap,5000),('lasky1',a.landrace,None),('lasky2',a.landrace2,None)]:
        print('Reading '+name,flush=True)
        panels[name],samples[name],reports[name]=scan_vcf(path,limit)
    overlap=[]
    for sample in samples['lasky2']:
        prefix=sample.split('.')[0]
        if prefix in set(samples['sap']):overlap.append(dict(target_id=sample,proposed_source_id=prefix,rule='Exact SAP ID before first library dot; review/genotype confirmation required'))
    if overlap:
        with (a.output/'potential_source_target_aliases.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(overlap[0]),lineterminator='\n');w.writeheader();w.writerows(overlap)
    result=dict(vcfs=reports,target_logical_files_identical=reports['lasky1']['uncompressed_sha256']==reports['lasky2']['uncompressed_sha256'],
                target_variant_bodies_identical=reports['lasky1']['variant_body_sha256']==reports['lasky2']['variant_body_sha256'],
                potential_source_target_aliases=len(overlap),references={})
    (a.output/'vcf_scan.json').write_text(json.dumps(result,indent=2)+'\n')
    for assembly in ASSEMBLIES:
        try:
            print('Checking '+assembly,flush=True)
            fasta,provenance=download_reference(assembly,a.references,a.offline)
            result['references'][assembly]=dict(provenance=provenance,checks=reference_checks(fasta,panels))
        except (OSError,ValueError,subprocess.CalledProcessError) as e:
            result['references'][assembly]=dict(error=str(e))
        (a.output/'assembly_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sap',type=Path,default=DATA/'SAP/SAP_bialleles_MAF_0.05.vcf.gz')
    p.add_argument('--landrace',type=Path,default=DATA/'Lasky2015/vcf/sorghum_lasky_allchrom.vcf.gz')
    p.add_argument('--landrace2',type=Path,default=DATA/'Lasky2015/vcf/sorghum_lasky_allchrom2.vcf.gz')
    p.add_argument('--references',type=Path,default=Path('references'))
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--offline',action='store_true',help='Use pre-staged references; never download on compute nodes')
    main(p.parse_args())
