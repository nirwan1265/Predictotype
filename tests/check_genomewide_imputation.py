"""Synthetic chromosome aggregation checks; no Beagle or model fitting."""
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
import arabidopsis_genomewide_impute as m


class GenomewideChecks(unittest.TestCase):
    def test_counts_first_and_optional_subset(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for c in '12345':
                part=root/f'chr{c}';part.mkdir()
                roles=[dict(sample='r',role='reference'),dict(sample='t',role='target')]
                m.table(part/'samples.csv',roles,['sample','role'])
                anchor=dict(chromosome=c,position=1,reference_marker=f'{c}_1',reference_A1='A',reference_A2='C')
                m.table(part/'anchors_used.csv',[anchor],list(anchor))
                variants=[dict(marker=f'{c}_{p}',reference_af=.2) for p in (1,2)]
                m.table(part/'variants.csv',variants,list(variants[0]))
                (part/'settings.json').write_text(json.dumps(dict(reference_variants=2)))
                (part/'input_files.json').write_text('[]')
                with gzip.open(part/'imputed.vcf.gz','wt') as f:
                    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tt\n')
                    for p in (1,2):f.write(f'{c}\t{p}\t{c}_{p}\tC\tA\t.\tPASS\tDR2=0.9\tDS\t0.25\n')
            with contextlib.redirect_stdout(io.StringIO()):m.aggregate(root,0,.8)
            self.assertFalse((root/'prediction_panel').exists())
            self.assertEqual(json.loads((root/'genomewide_counts.json').read_text())['quality_passing_variants'],10)
            with contextlib.redirect_stdout(io.StringIO()):m.aggregate(root,8,.8)
            with np.load(root/'prediction_panel/imputed_dosages.npz') as z:
                self.assertEqual(z['dosage'].shape,(1,8));self.assertTrue(np.all(z['dosage']==.25))
                self.assertEqual({v.split('_')[0] for v in z['markers']},set('12345'))
            self.assertEqual(len(m.spaced_indices(10,10)),10)
            with self.assertRaises(ValueError):m.spaced_indices(3,5)


if __name__=='__main__':unittest.main()
