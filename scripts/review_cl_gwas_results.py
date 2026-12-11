"""Check and archive completed CL scans and positional annotations; no GWAS fitting."""
import argparse
import csv
import gzip
import json
import math
import shutil
from pathlib import Path
from annotate_d13c_gwas import read, write, sha, parse_gff, annotate_site

BASE = Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-cl-ld-gwas-comparison'
ROOT = Path(__file__).resolve().parents[1]
REVIEWED = {
    'AT5G23150': ('HUA2', 'Flowering and natural variation in shoot morphology',
                  'https://pubmed.ncbi.nlm.nih.gov/17764945/'),
    'AT3G15270': ('SPL5', 'Cauline leaf number: redundant SPL3/4/5 mutant evidence',
                  'https://pmc.ncbi.nlm.nih.gov/articles/PMC4991793/'),
    'AT3G57920': ('SPL15', 'Cauline leaf identity and floral transition; redundant SPL functions',
                  'https://pmc.ncbi.nlm.nih.gov/articles/PMC12177290/'),
    'AT4G22950': ('AGL19', 'Floral activation and FLC-independent vernalization response',
                  'https://pmc.ncbi.nlm.nih.gov/articles/PMC1482485/'),
    'AT3G04610': ('FLK', 'Promotes flowering by repressing FLC',
                  'https://pmc.ncbi.nlm.nih.gov/articles/PMC515126/'),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scores', type=Path, default=BASE/'atpoly-cl-genomewide-ld-external-models-1549837fca68a/cauline-leaf-number-predicted-score-gwas-154982cd1b3b')
    p.add_argument('--paired', type=Path, default=BASE/'model-comparison-154986a715abe/cl-exploratory-gwas-1549854e2fee7/paired_measured_targets')
    p.add_argument('--gff', type=Path, default=Path.home()/'Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3')
    p.add_argument('--output', type=Path, default=ROOT/'docs/results/cl_score_review')
    args = p.parse_args()
    out = args.output; out.mkdir(parents=True, exist_ok=True)
    provenance = []

    def record(path):
        provenance.append(dict(path=str(path.resolve()), sha256=sha(path)))

    summary = read(args.scores/'summary.csv')
    design = json.loads((args.scores/'design.json').read_text())
    assert design['trait']=='CL' and design['selection']=='ld'
    assert len(summary)==9 and {r['model'] for r in summary}==set(design['models'])
    strict = set()
    for r in summary:
        assert r['status']=='ok' and int(r['n'])==194
        path = args.scores/(r['model']+'_associations.csv')
        record(path); n=0; finite=0; within=0; across=0
        with path.open() as f:
            for a in csv.DictReader(f):
                n+=1
                v=float(a['p_value']); finite+=math.isfinite(v)
                assert 0<=v<=1
                assert math.isclose(float(a['p_bonferroni_model']),min(1,v*int(r['n_snps'])),rel_tol=1e-10,abs_tol=1e-15)
                assert math.isclose(float(a['p_bonferroni_all_models']),min(1,v*int(r['n_snps'])*len(summary)),rel_tol=1e-10,abs_tol=1e-15)
                within+=float(a['p_bonferroni_model'])<.05
                if float(a['p_bonferroni_all_models'])<.05:
                    across+=1; strict.add((r['model'],a['marker']))
        assert n==int(r['n_snps']) and finite==int(r['n_testable'])
        assert within==int(r['bonferroni_model_hits']) and across==int(r['bonferroni_all_models_hits'])

    ann = args.scores/'gene_annotation'
    manifest=json.loads((ann/'provenance.json').read_text())
    for entry in manifest['files']:
        assert sha(Path(entry['path']))==entry['sha256'], entry['path']
    annotated=read(ann/'all_models_significant_snp_genes.csv')
    assert all((r['model'],r['marker']) in strict for r in annotated)
    assert len({marker for _,marker in strict})==manifest['all_models_unique_snps']
    for path in sorted(ann.iterdir()):
        if path.suffix in ('.csv','.json','.md'):
            record(path)
            dest=out/'score_annotation';dest.mkdir(exist_ok=True)
            shutil.copy2(path,dest/path.name)
    for path in (args.scores/'summary.csv',args.scores/'design.json'):
        record(path);shutil.copy2(path,out/('scores_'+path.name))

    paired=read(args.paired/'paired_associations.csv')
    report=read(args.paired/'comparison_summary.csv')[0]
    measured=[r for r in paired if float(r['observed_p_bonferroni'])<.05]
    predicted=[r for r in paired if float(r['predicted_p_bonferroni'])<.05]
    assert len(paired)==int(report['n_snps'])
    assert len(measured)==int(report['observed_bonferroni_hits'])
    assert len(predicted)==int(report['predicted_bonferroni_hits'])
    assert len({r['marker'] for r in measured}&{r['marker'] for r in predicted})==int(report['shared_bonferroni_markers'])
    for r in paired:
        for prefix in ('observed','predicted'):
            assert math.isclose(float(r[prefix+'_p_bonferroni']),min(1,float(r[prefix+'_p'])*len(paired)),rel_tol=1e-10,abs_tol=1e-15)
    sites={(r['chromosome'],int(r['position'])) for r in measured}
    genes,contexts,_=parse_gff(args.gff,sites)
    measured_annotations=[]
    for r in measured:
        for gene in annotate_site(r['chromosome'],int(r['position']),genes,contexts,10000):
            measured_annotations.append(dict(**r,**gene))
    write(out/'measured_target_significant_snps.csv',measured,list(paired[0]))
    if measured_annotations:
        write(out/'measured_target_snp_genes.csv',measured_annotations,list(measured_annotations[0]))
    for name in ('comparison_summary.csv','outcomes.csv'):
        path=args.paired/name;record(path);shutil.copy2(path,out/('paired_'+name))
    record(args.paired/'paired_associations.csv');record(args.gff)
    supports=[]
    for kind,rows in [('predicted_score_194',annotated),('measured_CL_86',measured_annotations)]:
        for r in rows:
            if r['gene_id'] not in REVIEWED:continue
            name,evidence,url=REVIEWED[r['gene_id']]
            supports.append(dict(scan=kind,model=r.get('model','observed'),marker=r['marker'],
                gene_id=r['gene_id'],gene_name=name,distance_bp=r['distance_to_gene_bp'],
                overlapping_features=r['overlapping_features'],
                p_value=r['p_value'] if kind=='predicted_score_194' else r['observed_p'],
                adjusted_p=r['p_bonferroni_all_models'] if kind=='predicted_score_194' else r['observed_p_bonferroni'],
                correction='nine_models_x_markers' if kind=='predicted_score_194' else 'within_measured_scan',
                published_evidence=evidence,reference_url=url))
    write(out/'literature_candidate_support.csv',supports,list(supports[0]))
    selected={r['marker'] for r in supports}
    write(out/'reviewed_markers_paired_results.csv',[r for r in paired if r['marker'] in selected],list(paired[0]))
    # Complete compact plotting archives; no thinning or genotype/model fitting.
    fields=['model','marker','chromosome','position','p_value']
    with gzip.open(out/'score_associations.csv.gz','wt',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');writer.writeheader()
        for metric in summary:
            with (args.scores/(metric['model']+'_associations.csv')).open() as src:
                for r in csv.DictReader(src):
                    writer.writerow(dict(model=metric['model'],**{k:r[k] for k in fields if k!='model'}))
    with gzip.open(out/'paired_associations.csv.gz','wt',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');writer.writeheader()
        for outcome in ('observed','predicted'):
            for r in paired:
                writer.writerow(dict(model=outcome,marker=r['marker'],chromosome=r['chromosome'],
                    position=r['position'],p_value=r[outcome+'_p']))
    chromosomes=[]
    with args.gff.open() as f:
        for line in f:
            if line.startswith('##sequence-region '):
                _,chrom,start,end=line.split()
                if chrom in ('1','2','3','4','5'):
                    assert int(start)==1
                    chromosomes.append(dict(chromosome=int(chrom),length_bp=int(end)))
    assert {r['chromosome'] for r in chromosomes}=={1,2,3,4,5}
    write(out/'chromosomes.csv',sorted(chromosomes,key=lambda r:r['chromosome']),['chromosome','length_bp'])
    record(Path(__file__))
    (out/'review_provenance.json').write_text(json.dumps(dict(scores=str(args.scores),paired=str(args.paired),
        gff=str(args.gff),window_bp=10000,review_scope='Five illustrative literature-supported candidates; not exhaustive or an enrichment test',
        files=provenance),indent=2)+'\n')
    print('Verified nine score scans, annotation hashes and paired scan counts/corrections.')
    print(f'Score scans: {len({m for _,m in strict})} distinct strict SNPs; measured targets: {len(measured)} significant SNPs.')
    print('Archived review tables to',out)


if __name__=='__main__':main()
