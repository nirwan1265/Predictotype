"""Read-only build, allele and sample audit for NAM and Romero Navarro targets."""
import argparse,csv,gzip,json,subprocess,zipfile
from pathlib import Path
from collections import Counter,defaultdict
V4=[307041717,244442276,235667834,246994605,223902240,174033170,182381542,181122637,159769782,150982314]
def rows(path):
 with open(path) as f:return list(csv.DictReader(f))
def main(a):
 a.out.mkdir(exist_ok=False,parents=True)
 raw=Path(a.root)/'Ames_Goodman/ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz'
 with gzip.open(raw,'rt') as f:
  for line in f:
   if line.startswith('#CHROM'):
    rawids=line.rstrip().split('\t')[9:];break
 assert len(set(rawids))==len(rawids)
 source=rows(Path(a.root)/'maize-panel-417/samples.csv')
 source_names={r['sample'] for r in source}
 candidates=rows(a.nam)
 for r in candidates:
  r['metadata_sample']=r['sample']
  r['sample']=r['dna_sample']+':'+r['sample'].rsplit(':',1)[-1]
 assert len({r['sample'] for r in candidates})==len(candidates)
 counts=Counter(r['dna_sample'] for r in candidates)
 nam=[r for r in candidates if counts[r['dna_sample']]==1 and r['sample'] in rawids
      and r['sample'] not in source_names]
 assert nam
 with (a.out/'nam_samples.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(nam[0]),lineterminator='\n');w.writeheader();w.writerows(nam)
 indexed=Path(a.root)/'Ames_Goodman/maize-genomewide-imputation/indexed/ames.bcf'
 fmt='%CHROM\t%POS\t%ID\t%REF\t%ALT\n'
 p=subprocess.Popen(['bcftools','query','-f',fmt,str(indexed)],stdout=subprocess.PIPE,text=True)
 lookup={};duplicates=set();refqc=Counter()
 for line in p.stdout:
  c,pos,ident,ref,alt=line.rstrip().split('\t')
  if c not in map(str,range(1,11)) or len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt:
   refqc['unsupported']+=1;continue
  if ident in lookup:duplicates.add(ident)
  lookup[ident]=(c,int(pos),ref,alt)
 assert p.wait()==0
 for ident in duplicates:lookup.pop(ident,None)
 reports=[];allids=None
 with gzip.open(a.out/'landrace_v2_to_v4.tsv.gz','wt') as output:
  output.write('marker\tchromosome\tv2_position\tv4_position\tref\talt\n')
  for c in range(1,11):
   v5path=a.landrace/f'chr{c}.txt'
   with v5path.open() as f:h=f.readline().rstrip().split('\t')
   assert len(h)==len(set(h))
   ids=h[11:]
   if allids is None:allids=ids
   assert ids==allids
   with v5path.open('rb') as f:
    f.seek(max(0,v5path.stat().st_size-30000))
    end=int(f.read().splitlines()[-1].split(b'\t')[3])
   zpath=a.landrace.parent/'dataverse_files'/f'AllZeaGBSv2.7_SEED_Beagle4_chr{c}.hmp.zip'
   stats=Counter()
   with zipfile.ZipFile(zpath) as z:
    members=[n for n in z.namelist() if n.endswith('.hmp.txt')]
    assert len(members)==1
    with z.open(members[0]) as f:
     orig=f.readline().decode().rstrip().split('\t')[11:]
     assert len(orig)==len(set(orig)) and set(ids)<=set(orig)
     seen=set()
     for line in f:
      s=line.split(b'\t',11)
      ident=s[0].decode();alleles=s[1].decode().split('/')
      stats['original_markers']+=1
      if ident in seen:raise ValueError('Duplicate original marker ID '+ident)
      seen.add(ident)
      match=lookup.get(ident)
      if match is None:stats['no_unambiguous_v4_id_match']+=1;continue
      chrom,pos,ref,alt=match
      if chrom!=str(c) or set(alleles)!={ref,alt} or len(alleles)!=2:
       stats['allele_or_chromosome_mismatch']+=1;continue
      if set(alleles) in ({'A','T'},{'C','G'}):
       stats['strand_ambiguous_excluded']+=1;continue
      stats['exact_nucleotide_candidates']+=1
      output.write(f'{ident}\t{chrom}\t{s[3].decode()}\t{pos}\t{ref}\t{alt}\n')
   reports.append(dict(chromosome=c,converted_samples=len(ids),converted_last_position=end,
    exceeds_v4_length=end>V4[c-1],**stats))
   print(reports[-1],flush=True)
 with (a.out/'landrace_samples.txt').open('w') as f:f.write('\n'.join(allids)+'\n')
 with (a.out/'summary.json').open('w') as f:
  json.dump(dict(nam_phenotype_matched_unique_line_candidates=len(counts),
   nam_unambiguous_single_library_present=len(nam),nam_multiple_library_lines=sum(v>1 for v in counts.values()),
   landrace_target_samples=len(allids),source_coordinate_file=str(indexed),
   reference_id_duplicates_excluded=len(duplicates),reference_qc=refqc,chromosomes=reports,
   limitations=['Coordinate correspondence uses unique GBS marker IDs and exact nucleotide compatibility.',
    'Exceeding v4 length rejects v4 compatibility but alone does not prove v5 provenance.',
    'Genotype-duplicate and cross-population identity checks remain necessary.',
    'Original landrace genotypes were previously imputed using Beagle4, not raw truth.',
    'No imputation or phenotype models run by this audit.']),f,indent=2)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--root',type=Path,default=Path('/share/maize/ntanduk/imputation'))
 p.add_argument('--landrace',type=Path,default=Path('/rsstu/users/r/rrellan/sara/ZeaGEA/RomeroNavarro2017/v5_hapmap'))
 p.add_argument('--nam',type=Path,default=Path('inputs/nam_candidates.csv'))
 p.add_argument('--out',type=Path,default=Path('audit'))
 main(p.parse_args())
