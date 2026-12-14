"""Check new trait labels and stricter batch annotation without fitting models."""
import contextlib
import csv
import importlib.util
import io
import json
from pathlib import Path
import tempfile

root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('annotate',root/'scripts/annotate_maize_regional_gwas.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)
    (path/'design.json').write_text(json.dumps(dict(trait='SACC',genome_build='AGPv4')))
    (path/'summary.csv').write_text('model,status\nrrblup,ok\ncnn,skipped_degenerate_outcome\n')
    fields=['marker','chromosome','position','ref','alt','p_value','p_primary','p_batch','p_bonferroni_model','q_bh_model']
    rows=[['1:100:A:C','1',100,'A','C',.001,.01,.5,.001,.001],
          ['1:1000:A:C','1',1000,'A','C',.0001,.001,.02,.0001,.0001]]
    with (path/'rrblup_associations.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(fields);writer.writerows(rows)
    gff=path/'annotation.gff3'
    gff.write_text('##gff-version 3\n##genome-build AGPv4\n'
        '1\ttest\tgene\t90\t110\t.\t+\t.\tID=Zm00001d000001\n'
        '1\ttest\tgene\t990\t1010\t.\t+\t.\tID=Zm00001d000002\n')
    with contextlib.redirect_stdout(io.StringIO()):
        module.run(path,gff,25)
        module.run(path,gff,25,path/'batch','p_batch')
    def genes(directory):
        with (directory/'predicted_primary_candidate_genes.csv').open() as f:
            return {r['gene_id'] for r in csv.DictReader(f)}
    assert genes(path/'gene_annotation')=={'Zm00001d000001','Zm00001d000002'}
    assert genes(path/'batch')=={'Zm00001d000002'}
    (path/'design.json').write_text(json.dumps(dict(trait='SACC',genome_build='AGPv5')))
    try:module.run(path,gff,25)
    except ValueError:pass
    else:raise AssertionError('Wrong genome build accepted')
print('Trait and batch annotation checks passed. No models fitted.')
