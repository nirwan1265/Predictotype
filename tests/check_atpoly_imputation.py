"""Synthetic preparation/export checks. No Beagle or real data."""
import contextlib
import gzip
import io
import json
from pathlib import Path
import sys
import tarfile
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import arabidopsis_atpoly_impute as m


class AtPolyChecks(unittest.TestCase):
    def test_actual_target_calls_exclusion_and_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);audit=root/'audit';audit.mkdir();filtered=root/'filtered';filtered.mkdir()
            (root/'arabidopsis_1001.fam').write_text(''.join(f'{i} {i} 0 0 0 -9\n' for i in range(18)))
            (root/'arabidopsis_1001.bim').write_text(''.join(f'1 v{j} 0 {j+1} A C\n' for j in range(32)))
            y=np.array([[(i+j)%3 for i in range(18)] for j in range(32)])
            with (root/'arabidopsis_1001.bed').open('wb') as f:
                f.write(bytes([108,27,1]));code=[3,2,0]
                for row in y:
                    padded=list(row)+[0,0]
                    f.write(bytes(sum(code[int(padded[k+h])]<<(2*h) for h in range(4)) for k in range(0,20,4)))
            # Actual PED calls deliberately differ from BED; ensure PED supplies target genotypes.
            calls=['A A','C C']
            contents={'genotype.map':''.join(f'1 v{j} 0 {j+1}\n' for j in range(32)),
                'genotype.ped':''.join(f'{i} {i} 0 0 0 -9 '+' '.join([calls[i]]*32)+'\n' for i in (0,1))}
            with tarfile.open(root/'input.tar.gz','w:gz') as t:
                for name,text in contents.items():
                    b=text.encode();h=tarfile.TarInfo(name);h.size=len(b);t.addfile(h,io.BytesIO(b))
            (audit/'summary.json').write_text(json.dumps(dict(reference_directory=str(root),source_archive=str(root/'input.tar.gz'))))
            (audit/'target_FT10.csv').write_text('sample,FT10\n0,10\n1,20\n')
            cfg=dict(audit=str(audit),chromosome='1',start=1,end=32,max_missing=.05,maf=.01,
                anchor_concordance_threshold=.99,ne=10000,seed=123,cm_per_mb=1)
            (filtered/'settings.json').write_text(json.dumps(cfg));(filtered/'pilot.map').write_text('1 a 0 1\n1 b 1 32\n')
            rows=[dict(chromosome='1',position=j+1,target_marker=f'v{j}',reference_marker=f'v{j}',
                reference_A1='A',reference_A2='C',status='direct_candidate',paired_calls=2,matches=2) for j in range(24)]
            m.pilot.table(filtered/'accepted_anchors_genomewide.csv',rows,list(rows[0]))
            out=root/'out'
            with contextlib.redirect_stdout(io.StringIO()):m.prepare(SimpleNamespace(filtered=filtered),out)
            s=json.loads((out/'settings.json').read_text());self.assertEqual(s['reference_samples'],16);self.assertEqual(s['target_samples'],2)
            target=(out/'target.observed.vcf').read_text().splitlines()
            self.assertEqual(target[-1].split('\t')[-2:],['1/1','0/0'])
            reference=(out/'reference.unphased.vcf').read_text().splitlines()
            rh=next(r for r in reference if r.startswith('#CHROM')).split('\t')[9:]
            self.assertNotIn('0',rh);self.assertNotIn('1',rh)
            with gzip.open(out/'imputed.vcf.gz','wt') as f:
                f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t1\t0\n')
                for j in reversed(range(32)):
                    f.write(f'1\t{j+1}\tv{j}\tC\tA\t.\tPASS\tDR2=0.9\tGT:DS\t0|0:0\t1|1:2\n')
            with contextlib.redirect_stdout(io.StringIO()):m.summarize(out)
            with np.load(out/'imputed_dosages.npz') as saved:
                self.assertEqual(list(saved['samples']),['0','1']);self.assertEqual(saved['dosage'].shape,(2,32))
                np.testing.assert_array_equal(saved['dosage'][0],np.full(32,2))
                self.assertEqual(saved['markers'][0],'v0')
            result=json.loads((out/'imputation_summary.json').read_text())
            self.assertEqual(result['imputed_untyped_variants'],8);self.assertIsNone(result['empirical_accuracy'])

    def test_encoding(self):
        self.assertEqual(m.encode_pair('A','C','A','C'),1)
        self.assertEqual(m.encode_pair('0','C','A','C'),-1)
        with self.assertRaises(ValueError):m.encode_pair('G','G','A','C')


if __name__=='__main__':unittest.main()
