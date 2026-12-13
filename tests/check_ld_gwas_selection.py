"""Synthetic selection/export guards. Does not invoke PLINK, R GWAS or models."""
import contextlib
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import arabidopsis_ld_gwas_selection as selection
import export_arabidopsis_ld_gwas_panels as export


class SelectionChecks(unittest.TestCase):
    def test_explicit_tool_path_does_not_fall_back(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'Rscript'
            path.write_text('#!/bin/sh\nexit 0\n')
            self.assertIsNone(selection.resolve_tool('Rscript',str(path))[0])
            path.chmod(0o755)
            self.assertEqual(selection.resolve_tool('Rscript',str(path))[0],str(path))
            self.assertIsNone(selection.resolve_tool('Rscript',str(Path(tmp)/'missing'))[0])

    def test_source_only_and_strict_p_threshold(self):
        fam=[['a','a'],['b','b']]+[[str(i),str(i)] for i in range(12)]
        ref={r[1] for r in fam if r[1]!='b'};targets={'b'}
        y={r[1]:1.0 for r in fam}
        source=selection.source_samples(fam,ref,targets,y)
        self.assertNotIn('b',{r[1] for r in source})
        with self.assertRaises(ValueError):selection.source_samples(fam,ref|{'b'},targets,y)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'gwas.txt';path.write_text('rs p_value\na 0.049999\nb 0.05\nc nan\nd 0\ne 1\n')
            chosen,counts=selection.parse_gwas(path,.05)
            self.assertEqual(chosen,['a','d']);self.assertEqual(counts['invalid_p_values'],1)
            path.write_text('rs p_value\na .01\na .02\n')
            with self.assertRaises(ValueError):selection.parse_gwas(path,.05)

    def test_export_complete_sets_and_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gw=root/'genome';gw.mkdir();parts=[]
            roles=[dict(sample='r',role='reference'),dict(sample='t',role='target')]
            for c in '12345':
                d=gw/f'chr{c}';d.mkdir();parts.append(d)
                selection.table(d/'samples.csv',roles,['sample','role'])
                row=dict(chromosome=c,position=1,marker=f'v{c}',ref='C',alt='A',reference_af=.2,is_anchor=True)
                selection.table(d/'variants.csv',[row],list(row))
                a=dict(chromosome=c,position=1,reference_marker=f'v{c}',reference_A1='A',reference_A2='C')
                selection.table(d/'anchors_used.csv',[a],list(a))
                (d/'settings.json').write_text('{}');(d/'input_files.json').write_text('[]')
                with gzip.open(d/'imputed.vcf.gz','wt') as f:
                    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tt\n')
                    f.write(f'{c}\t1\tv{c}\tC\tA\t.\tPASS\t.\tDS\t0.5\n')
            files=[d/'imputed.vcf.gz' for d in parts]
            cfg=dict(genomewide=str(gw),target_ids=['t'],train_ids=['r'],min_dr2=.8,
                files=[dict(path=str(f),bytes=f.stat().st_size,mtime_ns=f.stat().st_mtime_ns) for f in files])
            (root/'settings.json').write_text(json.dumps(cfg));(root/'selection_summary.json').write_text(json.dumps(dict(ld_pruned_snps=2,gwas_selected_snps=0)))
            (root/'ld.snps').write_text('v5\nv1\n');(root/'gwas.snps').write_text('')
            with contextlib.redirect_stdout(io.StringIO()):result=export.export_panel(root,'ld')
            self.assertEqual(result['n_snps'],2)
            with np.load(root/'ld_panel/imputed_dosages.npz') as z:
                self.assertEqual(list(z['markers']),['v1','v5']);self.assertEqual(z['dosage'].shape,(1,2))
            self.assertEqual(export.export_panel(root,'gwas')['status'],'no_selected_snps')
            (root/'ld.snps').write_text('v2\nv3\n')
            with self.assertRaises(ValueError):export.export_panel(root,'ld')


if __name__=='__main__':unittest.main()
