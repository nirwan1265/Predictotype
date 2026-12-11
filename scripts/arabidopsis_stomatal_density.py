"""Stomatal density: prepare a frozen cohort, source-only QC/LD, then export.

Preparation reads phenotype/ID metadata only. No models or GWAS are launched.
Trait: AraPheno 748, stomata per square millimeter; retain published accession means.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from audit_arabidopsis_nutrients import BASE, download, table
from arabidopsis_trait_cohort import checksum, load_cohort, source_cohort, validate_cohort

SCRIPTS = Path(__file__).resolve().parent
URL = 'https://arapheno.1001genomes.org/rest/phenotype/748/values.json'


def observations(rows):
    values = {}
    for row in rows:
        sid = str(row['accession_id'])
        if not sid or sid == 'None':
            raise ValueError('Missing accession ID')
        # JSON null is missing; do not replace missing phenotypes with zero.
        if row['phenotype_value'] is None:
            continue
        value = float(row['phenotype_value'])
        if not math.isfinite(value):
            raise ValueError('Non-finite STOMATAL_DENSITY observation')
        if value < 0:
            raise ValueError('Negative stomatal density or missing sentinel; resolve before use')
        if sid in values:
            raise ValueError('Duplicate STOMATAL_DENSITY accession; resolve replicates explicitly')
        values[sid] = value
    return values


def prepare(a):
    root = a.audit_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    raw = root/'arapheno_748_values.json'
    if not raw.exists() and a.values.exists():
        shutil.copy2(a.values, raw)
    observed = observations(download(URL, raw))
    fam_ids = [r.split()[1] for r in a.fam.read_text().splitlines()]
    with (a.genomewide/'chr1/samples.csv').open() as f:
        roles = list(csv.DictReader(f))
    if len(fam_ids) != len(set(fam_ids)) or len(roles) != len({r['sample'] for r in roles}):
        raise ValueError('Duplicate genotype IDs')
    if any(r['role'] not in ('reference', 'target') for r in roles):
        raise ValueError('Unexpected genotype role')
    target = sorted(r['sample'] for r in roles if r['role'] == 'target')
    reference = {r['sample'] for r in roles if r['role'] == 'reference'}
    train = sorted((set(observed) & set(fam_ids)) - set(target))
    evaluation = sorted(set(observed) & set(target))
    if len(train) < 30 or len(evaluation) < 2:
        raise ValueError('Insufficient measured source/target accessions')
    source = root/'source_STOMATAL_DENSITY_training.csv'
    target_file = root/'target_STOMATAL_DENSITY_observed.csv'
    with tempfile.TemporaryDirectory(prefix='stomatal_density-', dir=root) as temp:
        tmp = Path(temp)
        table(tmp/source.name, [dict(IID=s, STOMATAL_DENSITY=observed[s]) for s in train], ['IID','STOMATAL_DENSITY'])
        table(tmp/target_file.name, [dict(sample=s, STOMATAL_DENSITY=observed[s]) for s in evaluation], ['sample','STOMATAL_DENSITY'])
        cohort = dict(trait='STOMATAL_DENSITY', units='stomata per mm2',
            train_ids=train, target_ids=target, evaluation_ids=evaluation,
            source_phenotypes=str(source), source_sha256=checksum(tmp/source.name),
            target_phenotypes=str(target_file), target_sha256=checksum(tmp/target_file.name),
            source_phenotype_id=748, target_phenotype_id=748,
            raw_sha256=checksum(raw), phenotype_url='https://arapheno.1001genomes.org/phenotype/748/',
            phenotype_note='Stomatal density (AraPheno 748), stomata per mm2. Published accession means retained on the original scale, without log transformation. Source and measured target outcomes are from the same controlled-growth study, not independent environmental replication. Unmeasured targets remain NA.',
            selection_policy='Source-only MAF >=0.01, missingness <=0.05, LD 50 kb / step 1 / r2 0.2. No GWAS selection or SNP cap.')
        validate_cohort(cohort)
        if set(target) & reference:
            raise ValueError('Target/imputation-reference overlap')
        manifest = root/'STOMATAL_DENSITY_cohort.json'
        if manifest.exists() and json.loads(manifest.read_text()) != cohort:
            raise ValueError('Frozen STOMATAL_DENSITY cohort changed; use new audit/selection directories')
        for path in (source, target_file):
            shutil.copy2(tmp/path.name, path)
        source_cohort(cohort, fam_ids, reference, target, {s:observed[s] for s in train})
        manifest.write_text(json.dumps(cohort, indent=2)+'\n')
    report = dict(trait='STOMATAL_DENSITY', units=cohort['units'], source_train=len(train),
        prediction_targets=len(target), measured_targets=len(evaluation),
        unmeasured_targets=len(target)-len(evaluation), source_target_overlap=0,
        source_range=[min(observed[s] for s in train), max(observed[s] for s in train)],
        selection_arms=['ld'], phenotype_url=cohort['phenotype_url'], manifest=str(manifest),
        interpretation='Absent from the downloaded AtPoly phenotype file; measurements for some target accessions exist in AraPheno 748. These targets are held out, not fitted.')
    (root/'cohort_summary.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))
    print('Metadata prepared only. No QC, LD, models or GWAS run.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', choices=['prepare','select','export','check-tools'])
    p.add_argument('--audit-dir', type=Path, default=BASE/'stomatal-density-phenotype-audit')
    p.add_argument('--selection-dir', type=Path, default=BASE/'atpoly-stomatal-density-ld')
    p.add_argument('--genomewide', type=Path, default=BASE/'atpoly-genomewide-imputation')
    p.add_argument('--fam', type=Path, default=BASE/'arabidopsis_1001.fam')
    p.add_argument('--values', type=Path, default=BASE/'novel-trait-audit/arapheno_748_values.json')
    p.add_argument('--plink')
    p.add_argument('--threads', type=int, default=2)
    a = p.parse_args()
    if a.threads < 1:
        p.error('--threads must be positive')
    if a.stage == 'prepare':
        prepare(a)
        return
    if a.stage == 'check-tools':
        command = [sys.executable, str(SCRIPTS/'arabidopsis_ld_gwas_selection.py'), '--ld-only','--check-tools']
    elif a.stage == 'select':
        manifest = a.audit_dir.resolve()/'STOMATAL_DENSITY_cohort.json'
        cohort = load_cohort(manifest)
        if cohort['trait'] != 'STOMATAL_DENSITY':
            raise ValueError('Expected STOMATAL_DENSITY cohort')
        command = [sys.executable, str(SCRIPTS/'arabidopsis_ld_gwas_selection.py'), '--ld-only',
            '--cohort', str(manifest), '--source-phenotypes', cohort['source_phenotypes'],
            '--genomewide', str(a.genomewide.resolve()), '--output', str(a.selection_dir.resolve()),
            '--threads', str(a.threads)]
    else:
        cfg = json.loads((a.selection_dir/'settings.json').read_text())
        if cfg.get('trait') != 'STOMATAL_DENSITY' or cfg.get('selection_arms') != ['ld']:
            raise ValueError('Expected STOMATAL_DENSITY LD-only selection')
        command = [sys.executable, str(SCRIPTS/'export_arabidopsis_ld_gwas_panels.py'),
            '--selection-dir', str(a.selection_dir.resolve()), '--arms','ld']
    if a.stage in ('select','check-tools') and a.plink:
        command.extend(['--plink', a.plink])
    subprocess.run(command, check=True)


if __name__ == '__main__':
    main()
