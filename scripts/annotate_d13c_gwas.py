"""Annotate saved predicted-score GWAS hits with Landadapt's TAIR10 GFF3.

No fitting or association scans. Uses 1-based inclusive intervals, a 10 kb
gene-body window like Landadapt, all overlapping genes, and nearest-gene ties.
No allele-specific functional consequences or causal genes are inferred.
"""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from urllib.parse import unquote

BASE = Path.home()/'Documents/Research/data/Arabidopsis/1001_Genomes_Data'
DEFAULT_RUN = BASE/'atpoly-d13c-ld/atpoly-d13c-genomewide-ld-external-models-1549829d840d6/d13c-predicted-score-gwas-154986703d842'
REPO = Path(__file__).resolve().parents[1]


def read(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows, fields):
    with Path(path).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
        writer.writeheader();writer.writerows(rows)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024), b''):h.update(block)
    return h.hexdigest()


def attributes(value):
    return {k:unquote(v) for k,v in (x.split('=',1) for x in value.split(';') if '=' in x)}


def chromosome(value):
    return str(value).removeprefix('Chr').removeprefix('chr')


def parse_gff(path, sites):
    genes = defaultdict(list);parents = {};features = defaultdict(list)
    limits = {};header = []
    positions = {c:sorted({p for cc,p in sites if cc==c}) for c in {cc for cc,p in sites}}
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):break
            if line.startswith('#'):
                if line.startswith('##sequence-region'):
                    _,c,start,end = line.split();limits[chromosome(c)] = (int(start),int(end))
                if line.startswith('#!'):header.append(line.strip())
                continue
            row = line.rstrip('\n').split('\t')
            if len(row)!=9:raise ValueError('Invalid GFF3 row')
            c,kind,start,end,strand = chromosome(row[0]),row[2],int(row[3]),int(row[4]),row[6]
            if c not in positions:continue
            points = positions[c]
            covered = points[bisect_left(points,start):bisect_right(points,end)]
            # Store all gene/transcript parent links, but only hit-site subfeatures.
            if kind not in ('gene','ncRNA_gene') and not covered and 'ID=transcript:' not in row[8]:continue
            a = attributes(row[8]);raw_id = a.get('ID','')
            if raw_id and 'Parent' in a:parents[raw_id] = a['Parent'].split(',')
            if kind in ('gene','ncRNA_gene'):
                gene_id = a.get('gene_id',raw_id.removeprefix('gene:'))
                genes[c].append(dict(raw_id=raw_id,gene_id=gene_id,gene_name=a.get('Name',gene_id),
                    chromosome=c,gene_start=start,gene_end=end,strand=strand,
                    biotype=a.get('biotype',kind),description=a.get('description','')))
            elif covered and 'Parent' in a:
                for point in covered:features[c,point].append((kind,a['Parent'].split(',')))
    raw_genes = {g['raw_id']:g for group in genes.values() for g in group}
    if len(raw_genes)!=sum(len(group) for group in genes.values()):raise ValueError('Duplicate gene IDs')
    def ancestor_genes(node, seen=None):
        seen = set() if seen is None else seen
        if node in seen:raise ValueError('GFF parent cycle')
        if node in raw_genes:return {raw_genes[node]['gene_id']}
        found = set()
        for parent in parents.get(node,[]):found.update(ancestor_genes(parent,seen|{node}))
        return found
    contexts = defaultdict(set)
    for site,rows in features.items():
        for kind,nodes in rows:
            for node in nodes:
                for gene_id in ancestor_genes(node):contexts[site,gene_id].add(kind)
    for c,p in sites:
        if c not in limits or not limits[c][0]<=p<=limits[c][1]:
            raise ValueError(f'SNP {c}:{p} outside declared GFF sequence bounds')
        if not genes[c]:raise ValueError('No genes for chromosome '+c)
    return genes,contexts,header


def gene_distance(position, gene):
    return max(gene['gene_start']-position,0,position-gene['gene_end'])


def annotate_site(c,p,genes,contexts,window):
    group = genes[c];distance = min(gene_distance(p,g) for g in group)
    chosen = [g for g in group if gene_distance(p,g)<=window or gene_distance(p,g)==distance]
    result = []
    for g in sorted(chosen,key=lambda g:(gene_distance(p,g),g['gene_id'])):
        d = gene_distance(p,g)
        overlap = d==0
        terms = contexts.get(((c,p),g['gene_id']),set())
        subfeatures = sorted(terms & {'CDS','exon','five_prime_UTR','three_prime_UTR'})
        context = ';'.join(subfeatures) if subfeatures else ('gene_body_no_exon_overlap' if overlap else 'intergenic')
        if overlap:direction = 'within_gene'
        elif g['strand']=='+':direction = 'upstream' if p<g['gene_start'] else 'downstream'
        elif g['strand']=='-':direction = 'upstream' if p>g['gene_end'] else 'downstream'
        else:direction = 'unknown_strand'
        result.append(dict(**{k:v for k,v in g.items() if k not in ('raw_id','chromosome')},
            distance_to_gene_bp=d,gene_relation='overlap' if overlap else ('within_window' if d<=window else 'nearest_outside_window'),
            is_nearest=d==distance,within_window=d<=window,position_relative_to_gene=direction,
            overlapping_features=context))
    return result


def significant(value):
    try:return math.isfinite(float(value)) and float(value)<.05
    except ValueError:return False


def run(a):
    source = a.gwas_dir.resolve();out = a.output.resolve()
    metrics = read(source/'summary.csv');hits = [];inputs = [source/'summary.csv']
    all_models = []
    for metric in metrics:
        model = metric['model'];all_models.append(model)
        if metric['status']!='ok':continue
        path = source/f'{model}_associations.csv';inputs.append(path)
        count_model = count_all = 0
        for row in read(path):
            per_model = significant(row['p_bonferroni_model'])
            all_model = significant(row['p_bonferroni_all_models'])
            count_model += per_model;count_all += all_model
            if not per_model:continue
            hits.append(dict(model=model,marker=row['marker'],chromosome=chromosome(row['chromosome']),
                position=int(row['position']),counted_allele=row['counted_allele'],
                beta=row['beta'],p_value=row['p_value'],p_bonferroni_model=row['p_bonferroni_model'],
                p_bonferroni_all_models=row['p_bonferroni_all_models'],passes_all_models=all_model))
        if count_model!=int(metric['bonferroni_model_hits']) or count_all!=int(metric['bonferroni_all_models_hits']):
            raise ValueError('Hit counts differ from GWAS summary: '+model)
    # No discoveries is a valid completed scan: retain empty tables and provenance.
    if len({(r['model'],r['marker']) for r in hits})!=len(hits):raise ValueError('Duplicate model-marker hits')
    sites = {(r['chromosome'],r['position']) for r in hits}
    genes,contexts,header = parse_gff(a.gff,sites)
    if not any('TAIR10' in line for line in header):raise ValueError('Expected TAIR10 annotation header')
    annotation = {site:annotate_site(*site,genes,contexts,a.window_bp) for site in sites}
    rows = [dict(**h,**gene) for h in hits for gene in annotation[h['chromosome'],h['position']]]
    strict = [r for r in rows if r['passes_all_models']]
    strict_hits = [r for r in hits if r['passes_all_models']]
    snps = []
    for site in sorted({(r['chromosome'],r['position']) for r in strict_hits}):
        subset = [h for h in strict_hits if (h['chromosome'],h['position'])==site]
        annot = annotation[site];nearest = [g for g in annot if g['is_nearest']]
        snps.append(dict(chromosome=site[0],position=site[1],markers=';'.join(sorted({h['marker'] for h in subset})),
            n_models=len(subset),models=';'.join(sorted(h['model'] for h in subset)),
            min_p=min(float(h['p_value']) for h in subset),
            overlapping_genes=';'.join(g['gene_id'] for g in annot if g['gene_relation']=='overlap'),
            overlapping_gene_names=';'.join(g['gene_name'] for g in annot if g['gene_relation']=='overlap'),
            nearest_genes=';'.join(g['gene_id'] for g in nearest),
            nearest_gene_names=';'.join(g['gene_name'] for g in nearest),
            nearest_distance_bp=nearest[0]['distance_to_gene_bp'],
            genes_within_window=';'.join(g['gene_id'] for g in annot if g['within_window'])))
    gene_summary = []
    for gene_id in sorted({r['gene_id'] for r in strict if r['within_window']}):
        records = [r for r in strict if r['gene_id']==gene_id and r['within_window']]
        first = records[0]
        gene_summary.append(dict(gene_id=gene_id,gene_name=first['gene_name'],description=first['description'],
            biotype=first['biotype'],models=';'.join(sorted({r['model'] for r in records})),
            n_models=len({r['model'] for r in records}),n_snps=len({r['marker'] for r in records}),
            snps=';'.join(sorted({r['marker'] for r in records})),
            minimum_distance_bp=min(r['distance_to_gene_bp'] for r in records),
            overlaps_any_hit=any(r['gene_relation']=='overlap' for r in records),
            min_p=min(float(r['p_value']) for r in records)))
    out.mkdir(parents=True,exist_ok=True)
    fields = list(rows[0]) if rows else [
        'model','marker','chromosome','position','counted_allele','beta','p_value',
        'p_bonferroni_model','p_bonferroni_all_models','passes_all_models',
        'gene_id','gene_name','gene_start','gene_end','strand','biotype','description',
        'distance_to_gene_bp','gene_relation','is_nearest','within_window',
        'position_relative_to_gene','overlapping_features']
    write(out/'per_model_significant_snp_genes.csv',rows,fields)
    write(out/'all_models_significant_snp_genes.csv',strict,fields)
    write(out/'all_models_significant_snps.csv',snps,list(snps[0]) if snps else ['chromosome','position'])
    write(out/'all_models_candidate_genes.csv',gene_summary,list(gene_summary[0]) if gene_summary else ['gene_id'])
    write(out/'all_models_overlapping_genes.csv',[r for r in gene_summary if r['overlaps_any_hit']],
        list(gene_summary[0]) if gene_summary else ['gene_id'])
    shared = []
    for left in all_models:
        aa = {r['marker'] for r in strict_hits if r['model']==left}
        for right in all_models:
            bb = {r['marker'] for r in strict_hits if r['model']==right}
            shared.append(dict(model_a=left,model_b=right,shared_snps=len(aa&bb),markers=';'.join(sorted(aa&bb))))
    write(out/'model_shared_snps.csv',shared,list(shared[0]))
    manifest = dict(gwas_dir=str(source),gff=str(a.gff.resolve()),gff_header=header,window_bp=a.window_bp,
        coordinate_system='1-based inclusive; assumes source marker positions are TAIR10; no liftover or genomic REF allele verification',
        landadapt_method='scripts/gwas_v2/01_snp_gene_orthogroup.R; Arabidopsis +/-10 kb gene-body window; all genes preserved here including ncRNA_gene',
        all_models_model_snp_hits=len(strict_hits),all_models_unique_snps=len(snps),
        all_models_snps_inside_genes=sum(bool(r['overlapping_genes']) for r in snps),
        all_models_unique_overlapping_genes=len({r['gene_id'] for r in strict if r['gene_relation']=='overlap'}),
        all_models_snps_without_gene_in_window=sum(not r['genes_within_window'] for r in snps),
        all_models_candidate_genes_in_window=len(gene_summary),per_model_model_snp_hits=len(hits),
        interpretation='Positional candidates from genotype-predicted score mapping, not proven delta-13C loci or causal genes. Feature labels are unions across annotated transcripts, not amino-acid consequences.',
        files=[dict(path=str(p.resolve()),sha256=sha(p)) for p in inputs+[a.gff,Path(__file__)]])
    (out/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:v for k,v in manifest.items() if k not in ('files','gff_header')},indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gwas-dir',type=Path,default=DEFAULT_RUN)
    p.add_argument('--gff',type=Path,default=Path.home()/'Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3')
    p.add_argument('--window-bp',type=int,default=10000)
    p.add_argument('--output',type=Path,default=REPO/'docs/results/d13c_score_annotation')
    a = p.parse_args()
    if a.window_bp<0:p.error('Window must be nonnegative')
    run(a)


if __name__=='__main__':main()
