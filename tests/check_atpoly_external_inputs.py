"""Synthetic genotype/phenotype alignment checks; no model fitting."""
import contextlib
import csv
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import prepare_atpoly_external_prediction as m


class ExternalInputChecks(unittest.TestCase):
    def test_source_exclusion_alleles_and_target_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);run=p/'run';run.mkdir();audit=p/'audit';audit.mkdir();filtered=p/'filtered';filtered.mkdir()
            ids=[str(i) for i in range(14)]
            (p/'arabidopsis_1001.fam').write_text(''.join(f'{i} {i} 0 0 0 -9\n' for i in ids))
            (p/'arabidopsis_1001.bim').write_text(''.join(f'1 v{j} 0 {j+1} A C\n' for j in range(3)))
            calls=np.array([[(i+j)%3 for i in range(14)] for j in range(3)])
            with (p/'arabidopsis_1001.bed').open('wb') as f:
                f.write(bytes([108,27,1]));code=[3,2,0]
                for row in calls:
                    row=list(row)+[0,0]
                    f.write(bytes(sum(code[int(row[k+h])]<<(2*h) for h in range(4)) for k in range(0,16,4)))
            (run/'settings.json').write_text(json.dumps(dict(filtered_pilot=str(filtered),chromosome='1',start=1,end=3)))
            (filtered/'settings.json').write_text(json.dumps(dict(audit=str(audit))))
            (audit/'summary.json').write_text(json.dumps(dict(reference_directory=str(p))))
            (audit/'target_FT10.csv').write_text('sample,FT10\n0,30\n1,40\n')
            (p/'source.csv').write_text('IID,FT10\n'+''.join(f'{i},{int(i)+1}\n' for i in ids))
            m.table(run/'samples.csv',[dict(sample=i,role='target' if i in ('0','1') else 'reference') for i in ids],['sample','role'])
            variants=[dict(chromosome='1',position=j+1,marker=f'v{j}',ref='C',alt='A',is_anchor=j==0) for j in range(3)]
            m.table(run/'variants.csv',variants,list(variants[0]))
            quality=[dict(**r,beagle_estimated_dr2=v) for r,v in zip(variants,['',.9,.2])]
            m.table(run/'variant_quality.csv',quality,list(quality[0]))
            np.savez(run/'imputed_dosages.npz',samples=np.array(['1','0']),markers=np.array(['v0','v1','v2']),
                dosage=np.array([[0,.2,.4],[2,1.8,1.6]]))
            files=[p/f'arabidopsis_1001.{s}' for s in ('bed','bim','fam')]
            (run/'input_files.json').write_text(json.dumps([dict(path=str(f),bytes=f.stat().st_size,mtime_ns=f.stat().st_mtime_ns) for f in files]))
            with contextlib.redirect_stdout(io.StringIO()):m.prepare(SimpleNamespace(imputation=run,output=p/'out',source_phenotypes=p/'source.csv',min_dr2=.8))
            ph=list(m.read_csv(p/'out/phenotypes.csv'))
            train=[r for r in ph if r['role']=='source_train'];test=[r for r in ph if r['role']=='target_test']
            self.assertEqual(len(train),12);self.assertFalse({'0','1'} & {r['sample'] for r in train})
            self.assertEqual([float(r['FT10']) for r in test],[30,40])
            with (p/'out/genotypes.tsv').open() as f:rows=list(csv.reader(f,delimiter='\t'))
            self.assertEqual(rows[0],['sample','v0','v1'])
            self.assertEqual(rows[-2],['0','2','1.8']);self.assertEqual(rows[-1],['1','0','0.2'])
            for r in rows[1:-2]:
                np.testing.assert_array_equal(np.array(r[1:],dtype=int),calls[:2,int(r[0])])

    def test_conflicting_phenotypes(self):
        with self.assertRaises(ValueError):m.phenotype_dict([dict(id='a',v=1),dict(id='a',v=2)],'id','v')


if __name__=='__main__':unittest.main()
