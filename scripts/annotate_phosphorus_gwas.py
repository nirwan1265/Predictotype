"""Annotate completed phosphorus score GWAS; never fit or scan models.

Uses the same GFF3 parser, positional rules and CSV schemas as the D13C export.
"""
import argparse
import contextlib
import io
import json
from pathlib import Path
import annotate_d13c_gwas as engine



def run(args):
    args.gwas_dir = args.gwas_dir.expanduser().resolve()
    args.gff = args.gff.expanduser().resolve()
    args.output = (args.output or args.gwas_dir/'gene_annotation').expanduser().resolve()
    design_path = args.gwas_dir/'design.json'
    design = json.loads(design_path.read_text())
    if design['trait'] != 'P31' or design['selection'] != 'ld' or design['units'] != 'original concentration units; physical unit unverified':
        raise ValueError('Expected a completed phosphorus LD score scan')
    summary = engine.read(args.gwas_dir/'summary.csv')
    if len(summary) != len(design['models']) or {r['model'] for r in summary} != set(design['models']):
        raise ValueError('Model summary differs from saved design')
    if not any(r['status']=='ok' for r in summary):
        raise ValueError('No successful GWAS scans; inspect summary.csv before annotation')
    with contextlib.redirect_stdout(io.StringIO()):
        engine.run(args)
    path = args.output/'provenance.json'
    manifest = json.loads(path.read_text())
    manifest.update(trait=design['trait'], units=design['units'],
        interpretation='Positional candidates from genotype-predicted phosphorus scores, not independently validated trait loci or causal genes. Feature labels are unions across annotated transcripts, not amino-acid consequences.')
    manifest['files'].extend(dict(path=str(p.resolve()),sha256=engine.sha(p))
                             for p in (design_path,Path(__file__)))
    path.write_text(json.dumps(manifest,indent=2)+'\n')
    fields = [k for k in summary[0] if k != 'associations_csv']
    engine.write(args.output/'gwas_summary.csv',
                 [{k:r[k] for k in fields} for r in summary],fields)
    (args.output/'README.md').write_text(
        '# Phosphorus predicted-score GWAS: positional annotation\n\n'
        f"Strict across-model set: {manifest['all_models_unique_snps']} distinct SNPs; "
        f"{manifest['all_models_unique_overlapping_genes']} directly overlapped genes; "
        f"{manifest['all_models_candidate_genes_in_window']} genes within the window.\n\n"
        'Primary threshold: saved across-model Bonferroni p < 0.05. '
        'The broader within-model significant set is saved separately. '
        'Empty tables mean no hits at that threshold, not failed prediction.\n\n'
        f"Gene-body window: ±{args.window_bp} bp. Coordinates assume TAIR10, "
        '1-based inclusive. The same GFF3 and annotation engine are used as for '
        'density and δ13C. Nearest genes outside the window are explicitly labelled; '
        'nearby genes are not established regulatory targets.\n\n'
        'Files: all_models_significant_snps.csv (distinct SNPs), '
        'all_models_significant_snp_genes.csv (expanded model–SNP–gene rows), '
        'all_models_overlapping_genes.csv (direct overlaps), '
        'all_models_candidate_genes.csv (window candidates), '
        'per_model_significant_snp_genes.csv (broader threshold), '
        'model_shared_snps.csv (pairwise support), gwas_summary.csv and provenance.json.\n\n'
        'These are genotype-derived score associations, not independent measured-trait '
        'discoveries. No allele consequences, literature validation, enrichment or '
        'causal gene assignments are performed automatically. Input hashes are in provenance.json.\n')
    # Separately annotate measured-target hits; do not mix them with score hits.
    paired = args.gwas_dir/'paired_measured_targets'
    observed_path = paired/'observed_associations.csv'
    if not observed_path.exists():
        manifest['measured_target_annotation_status']='unavailable: no completed measured-target associations'
        path.write_text(json.dumps(manifest,indent=2)+'\n')
        with (args.output/'README.md').open('a') as f:
            f.write('\nMeasured-target annotation unavailable: its scan did not produce an association table. This is not a zero-hit result.\n')
        print(json.dumps({k:v for k,v in manifest.items() if k not in ('files','gff_header')},indent=2))
        return
    observed = engine.read(observed_path)
    hits = [r for r in observed if engine.significant(r['p_bonferroni'])]
    sites = {(engine.chromosome(r['chromosome']),int(r['position'])) for r in hits}
    genes,contexts,_ = engine.parse_gff(args.gff,sites)
    rows=[]
    for r in hits:
        for gene in engine.annotate_site(engine.chromosome(r['chromosome']),int(r['position']),
                                        genes,contexts,args.window_bp):
            rows.append(dict(**r,**gene))
    engine.write(args.output/'measured_target_significant_snps.csv',hits,list(observed[0]))
    gene_fields=['gene_id','gene_name','gene_start','gene_end','strand','biotype','description',
                 'distance_to_gene_bp','gene_relation','is_nearest','within_window',
                 'position_relative_to_gene','overlapping_features']
    fields=list(rows[0]) if rows else list(observed[0])+gene_fields
    engine.write(args.output/'measured_target_snp_genes.csv',rows,fields)
    manifest['measured_target_significant_snps']=len(hits)
    manifest['measured_target_annotation_note']='Measured P31 scan; within-scan Bonferroni. Kept separate from nine-model score correction and annotations.'
    manifest['files'].extend(dict(path=str(f.resolve()),sha256=engine.sha(f))
        for f in (observed_path,paired/'comparison_summary.csv',paired/'scan_status.csv') if f.exists())
    if (paired/'scan_status.csv').exists():
        manifest['paired_scan_status']=engine.read(paired/'scan_status.csv')
    path.write_text(json.dumps(manifest,indent=2)+'\n')
    with (args.output/'README.md').open('a') as f:
        f.write(f'\nSeparate measured-P31 scan: {len(hits)} significant SNPs (within-scan Bonferroni). '
                'See measured_target_significant_snps.csv and measured_target_snp_genes.csv. '
                'These observations were not substituted into any predicted-score scan.\n')
        failed=[r['outcome'] for r in manifest.get('paired_scan_status',[]) if r['status']!='ok']
        if failed:
            f.write('\nPaired comparison incomplete: '+', '.join(failed)+
                    ' did not finish. Missing hit counts and overlap are NA, not zero.\n')
    print(json.dumps({k:v for k,v in manifest.items() if k not in ('files','gff_header')},indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gwas-dir',type=Path,required=True)
    p.add_argument('--gff',type=Path,default=Path.home()/'Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3')
    p.add_argument('--window-bp',type=int,default=10000)
    p.add_argument('--output',type=Path,help='Default: gene_annotation inside the supplied GWAS run')
    args = p.parse_args()
    if args.window_bp < 0:
        p.error('Window must be nonnegative')
    run(args)


if __name__ == '__main__':
    main()
