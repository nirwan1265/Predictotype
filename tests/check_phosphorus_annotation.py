"""Synthetic saved-association/GFF tests only; no GWAS or model fitting."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import annotate_phosphorus_gwas as workflow


class AnnotationChecks(unittest.TestCase):
    def test_strict_broader_and_zero_hits(self):
        for p in (0.001,0.03,0.9):
            with self.subTest(p=p), tempfile.TemporaryDirectory() as temp:
                root=Path(temp);gff=root/'tiny.gff3'
                gff.write_text('##gff-version 3\n#!genome-version TAIR10\n'
                    '##sequence-region 1 1 1000\n'
                    '1\tx\tgene\t100\t200\t.\t+\t.\tID=gene:A;gene_id=A;Name=A\n')
                design=dict(trait='P31',selection='ld',units='original concentration units; physical unit unverified',models=['rnn','svm'])
                (root/'design.json').write_text(json.dumps(design))
                summary=[]
                for model in design['models']:
                    row=dict(marker='v1',chromosome=1,position=150,counted_allele='A',beta=.2,
                             p_value=p,p_bonferroni_model=p,p_bonferroni_all_models=min(1,2*p))
                    workflow.engine.write(root/f'{model}_associations.csv',[row],list(row))
                    summary.append(dict(model=model,status='ok',bonferroni_model_hits=int(p<.05),
                                        bonferroni_all_models_hits=int(2*p<.05)))
                workflow.engine.write(root/'summary.csv',summary,list(summary[0]))
                paired=root/'paired_measured_targets';paired.mkdir()
                obs=dict(marker='v1',chromosome=1,position=150,counted_allele='A',beta=.2,
                         se=.1,p_value=p,p_bonferroni=p,q_bh=p)
                workflow.engine.write(paired/'observed_associations.csv',[obs],list(obs))
                (paired/'comparison_summary.csv').write_text('n,n_snps\n16,1\n')
                (paired/'scan_status.csv').write_text('outcome,status,error\nobserved,ok,\npredicted,failed,Degenerate phenotype residual variance\n')
                args=SimpleNamespace(gwas_dir=root,gff=gff,window_bp=10,output=None)
                with contextlib.redirect_stdout(io.StringIO()):workflow.run(args)
                out=root/'gene_annotation';manifest=json.loads((out/'provenance.json').read_text())
                self.assertEqual(manifest['trait'],'P31')
                self.assertEqual(manifest['measured_target_significant_snps'],int(p<.05))
                self.assertEqual(manifest['paired_scan_status'][1]['status'],'failed')
                self.assertIn('Paired comparison incomplete',(out/'README.md').read_text())
                self.assertEqual(len(workflow.engine.read(out/'measured_target_snp_genes.csv')),int(p<.05))
                self.assertEqual(manifest['units'],'original concentration units; physical unit unverified')
                self.assertEqual(manifest['all_models_unique_snps'],int(2*p<.05))
                self.assertEqual(manifest['per_model_model_snp_hits'],2*int(p<.05))
                strict=workflow.engine.read(out/'all_models_significant_snp_genes.csv')
                self.assertEqual(len(strict),2*int(2*p<.05))
                self.assertTrue((out/'README.md').exists())
                design['trait']='STOMATAL_DENSITY'
                (root/'design.json').write_text(json.dumps(design))
                with self.assertRaisesRegex(ValueError,'phosphorus'):
                    workflow.run(args)


if __name__=='__main__':unittest.main()
