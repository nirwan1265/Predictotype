"""Export compact audit counts without publishing phenotype values or sample IDs."""
import csv
import json
import statistics
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'sorghum-lipids-work'
OUT=ROOT/'result/sorghum_lipid_gwas/audit'


def read(path):
    return json.loads(path.read_text())


def main():
    initial=read(WORK/'audit-01/audit.json')
    assembly=read(WORK/'assembly-02/assembly_audit.json')
    rebuilt=read(WORK/'lasky-hapmap-v3-01/report.json')
    diagnosis=read(WORK/'coordinate_diagnosis.json')
    jobs=read(WORK/'pilot_jobs.json')
    reference=assembly['references']['GCF_000003195.3_Sorghum_bicolor_NCBIv3']
    results=dict(source_genotype_samples=initial['files']['sap']['n_samples'],
                 exact_phenotype_matching=initial['matching_counts'],
                 target_genotype_samples=initial['files']['landrace_2']['n_samples'],
                 supplied_target_variant_records=assembly['vcfs']['lasky2']['counts']['records'],
                 supplied_target_biallelic_snps=assembly['vcfs']['lasky2']['counts']['biallelic_snps'],
                 target_variant_bodies_identical=assembly['target_variant_bodies_identical'],
                 potential_source_target_aliases=assembly['potential_source_target_aliases'],
                 direct_reference_checks=reference['checks']['panels'],
                 small_coordinate_offset_rates={k:v['match_rate'] for k,v in diagnosis['shift_evidence'].items()},
                 original_hapmap_reference_match_rates=rebuilt['reference_match_rates'],
                 rebuilt_reference_matched_snps=rebuilt['retained_snps'],
                 reconstruction_complete=bool(rebuilt.get('complete')),
                 reference=reference['provenance'],jobs=jobs,
                 regional_preparation={},imputation_accuracy={},phenotype_models_fitted=False,
                 interpretation='The rebuilt SNP count describes lifted typed-target sites, not an imputed or LD-pruned prediction panel',
                 limitations=['Supplied converted VCFs failed reference checks; their exact conversion error remains unresolved.',
                              'Retained original HapMap SNPs require reciprocal coordinate mapping and destination-reference allele agreement.',
                              'Alias exclusions are conservative; regional concordance and other genomic duplicates require review.',
                              'Previously imputed HapMap calls are pseudo-truth; masked-call accuracy is not independent sequence validation.',
                              'No measured target lipid outcomes are available.'])
    for path in sorted((WORK/'pilot-preparation-01').glob('*/preparation.json')):
        region=dict(preparation=read(path),validation_design={})
        for mode in ('heldout_sap','masked_lasky'):
            settings=read(path.parent/mode/'settings.json')
            region['validation_design'][mode]={k:settings[k] for k in
                ('reference_samples','validation_samples','reference_snps','observed_anchors','hidden_sites')}
        aliases=path.parent/'alias_concordance.csv'
        if aliases.exists():
            with aliases.open(newline='') as f:rows=list(csv.DictReader(f))
            values=[float(r['concordance']) for r in rows if int(r['called_pairs'])>=200
                    and r['concordance'] not in ('','None')]
            region['known_prefix_alias_check']=dict(pairs=len(rows),pairs_with_at_least_200_calls=len(values),
                median_concordance=statistics.median(values) if values else None,
                interpretation='Regional cross-platform agreement; does not establish identity or imputation accuracy')
        results['regional_preparation'][path.parent.name]=region
    for path in sorted((WORK/'pilot-validation-01').glob('*/*/accuracy_summary.json')):
        results['imputation_accuracy'][str(path.relative_to(WORK/'pilot-validation-01'))]=read(path)
    genomewide_jobs=WORK/'genomewide_jobs.json'
    if genomewide_jobs.exists():results['genomewide_jobs']=read(genomewide_jobs)
    genomewide_manifest=WORK/'genomewide_manifest.json'
    if genomewide_manifest.exists():
        frozen=read(genomewide_manifest)
        results['genomewide_design']={key:frozen[key] for key in
            ('genome_build','source_samples','input_targets','retained_targets','excluded_prefix_aliases','controls')}
        results['genomewide_design']['windows_per_chromosome']={chrom:sum(w['chromosome']==chrom for w in frozen['windows'])
            for chrom in sorted({w['chromosome'] for w in frozen['windows']})}
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
    if results['imputation_accuracy']:
        rows=[dict(chromosome=key.split('/')[0],mode=key.split('/')[1],**values)
              for key,values in results['imputation_accuracy'].items()]
        with (OUT/'pilot_accuracy.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)
    print(json.dumps(dict(reconstruction_complete=results['reconstruction_complete'],
                          target_snps=results['rebuilt_reference_matched_snps'],
                          available_accuracy_summaries=len(results['imputation_accuracy']),jobs=jobs),indent=2))


if __name__=='__main__':
    main()
