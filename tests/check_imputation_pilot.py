"""Synthetic checks only. No real genotypes, Java, Beagle, or model fitting."""
import contextlib
import csv
import gzip
import importlib.util
import io
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np

spec=importlib.util.spec_from_file_location('pilot',Path(__file__).resolve().parents[1]/'scripts/arabidopsis_imputation_pilot.py')
pilot=importlib.util.module_from_spec(spec);spec.loader.exec_module(pilot)


class PilotChecks(unittest.TestCase):
    def test_masking_decoding_and_scoring(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);audit=root/'audit';audit.mkdir();out=root/'out'
            ids=[str(i) for i in range(20)]
            (root/'arabidopsis_1001.fam').write_text(''.join(f'{s} {s} 0 0 0 -9\n' for s in ids))
            (root/'arabidopsis_1001.bim').write_text(''.join(f'1 v{j} 0 {j+1} A C\n' for j in range(120)))
            # Encode A1 dosages using known PLINK bit codes, including heterozygotes.
            calls=np.array([[(j+i)%3 for i in range(20)] for j in range(120)])
            with (root/'arabidopsis_1001.bed').open('wb') as f:
                f.write(bytes([108,27,1]));code=[3,2,0]
                for row in calls:
                    f.write(bytes(sum(code[int(row[k+h])] << (2*h) for h in range(4)) for k in range(0,20,4)))
            (audit/'summary.json').write_text(json.dumps(dict(reference_directory=str(root))))
            (audit/'target_FT10.csv').write_text('sample,FT10\n0,10\n')
            pilot.table(audit/'marker_compatibility.csv',[dict(status='direct_candidate',chromosome='1',
                position=j+1,reference_marker=f'v{j}',reference_A1='A',reference_A2='C') for j in range(30)],
                ['status','chromosome','position','reference_marker','reference_A1','reference_A2'])
            a=SimpleNamespace(audit=audit,seed=123,holdout=3,chromosome='1',start=1,end=120,buffer=0,
                maf=.01,max_missing=.05,cm_per_mb=1,ne=10000)
            with contextlib.redirect_stdout(io.StringIO()):pilot.prepare(a,out)
            roles=list(pilot.read_csv(out/'samples.csv'))
            self.assertNotIn('0',[r['sample'] for r in roles])
            ref={r['sample'] for r in roles if r['role']=='reference'}
            val={r['sample'] for r in roles if r['role']=='validation'}
            self.assertFalse(ref & val);self.assertEqual(len(val),3)
            target=[line for line in (out/'target.masked.vcf').read_text().splitlines() if not line.startswith('#')]
            self.assertEqual(len(target),30)
            truth=np.load(out/'hidden_truth.npz');meta=list(pilot.read_csv(out/'hidden_sites.csv'))
            self.assertEqual(len(meta),90)
            np.testing.assert_array_equal(truth['dosage'],calls[30:,[int(s) for s in truth['samples']]])
            self.assertEqual(target[0].split('\t')[3:5],['C','A'])
            # Reverse sample order to exercise ID alignment in scorer.
            order=list(reversed(range(3)))
            with gzip.open(out/'imputed.vcf.gz','wt') as f:
                f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(truth['samples'][order])+'\n')
                for r,y in zip(meta,truth['dosage']):
                    values=['0|0','0|1','1|1']
                    f.write(f'1\t{r["position"]}\t{r["marker"]}\tC\tA\t.\tPASS\t.\tGT:DS\t'+
                        '\t'.join(values[int(y[j])]+':'+str(y[j]) for j in order)+'\n')
            with contextlib.redirect_stdout(io.StringIO()):pilot.score(out)
            result=json.loads((out/'accuracy_summary.json').read_text())
            self.assertEqual(result['hard_call_concordance'],1)
            self.assertEqual(result['minor_allele_carrier_concordance'],1)
            self.assertEqual(result['dosage_rmse'],0)
            self.assertAlmostEqual(result['mean_per_site_dosage_r2'],1)


if __name__=='__main__':unittest.main()
