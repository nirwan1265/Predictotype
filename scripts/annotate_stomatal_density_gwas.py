"""Annotate completed stomatal-density score GWAS; never fit or scan models.

Uses the same GFF3 parser, positional rules and CSV schemas as the D13C export.
"""
import argparse
import contextlib
import io
import json
from pathlib import Path
import annotate_d13c_gwas as engine

DEFAULT_RUN = engine.BASE/'atpoly-stomatal-density-ld/atpoly-stomatal-density-genomewide-ld-external-models-154982d6b09e4/stomatal-density-predicted-score-gwas-15498330f0d90'


def run(args):
    design_path = args.gwas_dir/'design.json'
    design = json.loads(design_path.read_text())
    if design['trait'] != 'STOMATAL_DENSITY' or design['selection'] != 'ld':
        raise ValueError('Expected a completed stomatal-density LD score scan')
    summary = engine.read(args.gwas_dir/'summary.csv')
    if len(summary) != len(design['models']) or {r['model'] for r in summary} != set(design['models']):
        raise ValueError('Model summary differs from saved design')
    with contextlib.redirect_stdout(io.StringIO()):
        engine.run(args)
    path = args.output/'provenance.json'
    manifest = json.loads(path.read_text())
    manifest.update(trait=design['trait'], units=design['units'],
        interpretation='Positional candidates from genotype-predicted stomatal-density scores, not independently validated trait loci or causal genes. Feature labels are unions across annotated transcripts, not amino-acid consequences.')
    manifest['files'].extend(dict(path=str(p.resolve()),sha256=engine.sha(p))
                             for p in (design_path,Path(__file__)))
    path.write_text(json.dumps(manifest,indent=2)+'\n')
    fields = [k for k in summary[0] if k != 'associations_csv']
    engine.write(args.output/'gwas_summary.csv',
                 [{k:r[k] for k in fields} for r in summary],fields)
    print(json.dumps({k:v for k,v in manifest.items() if k not in ('files','gff_header')},indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gwas-dir',type=Path,default=DEFAULT_RUN)
    p.add_argument('--gff',type=Path,default=Path.home()/'Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3')
    p.add_argument('--window-bp',type=int,default=10000)
    p.add_argument('--output',type=Path,default=engine.REPO/'docs/results/stomatal_density_score_annotation')
    args = p.parse_args()
    if args.window_bp < 0:
        p.error('Window must be nonnegative')
    run(args)


if __name__ == '__main__':
    main()
