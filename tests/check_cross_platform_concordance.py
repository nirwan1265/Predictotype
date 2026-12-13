"""Synthetic integration checks; no actual genotypes or models."""
import contextlib
import csv
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np

spec=importlib.util.spec_from_file_location('concordance',Path(__file__).resolve().parents[1]/'scripts/arabidopsis_cross_platform_concordance.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


class ConcordanceChecks(unittest.TestCase):
    def test_missing_swapped_and_mismatched_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);audit=p/'audit';audit.mkdir();n=62
            y=np.random.default_rng(10).choice([0,2],size=(4,n))
            x=y.copy();x[0]=y[1];x[:,2]=2-y[:,2];x[2,0]=-1;x[3,1]=-2
            (p/'arabidopsis_1001.fam').write_text(''.join(f'{i} {i} 0 0 0 -9\n' for i in range(4)))
            (p/'arabidopsis_1001.bim').write_text(''.join(f'1 v{j} 0 {j+1} A '+('C' if j<60 else 'T')+'\n' for j in range(n)))
            with (p/'arabidopsis_1001.bed').open('wb') as f:
                f.write(bytes([108,27,1]));code={0:3,1:2,2:0}
                f.write(bytes(sum(code[int(y[i,j])]<<(2*i) for i in range(4)) for j in range(n)))
            ped=[]
            for i in range(4):
                calls=[]
                for j in range(n):
                    v=x[i,j];a2='C' if j<60 else 'T'
                    calls.extend(['0','0'] if v==-1 else ['G','G'] if v==-2 else ['A','A'] if v==2 else [a2,a2])
                ped.append(f'{i} {i} 0 0 0 -9 '+' '.join(calls))
            contents={'genotype.ped':'\n'.join(ped)+'\n','genotype.map':''.join(f'1 v{j} 0 {j+1}\n' for j in range(n))}
            with tarfile.open(p/'input.tar.gz','w:gz') as t:
                for name,text in contents.items():
                    b=text.encode();info=tarfile.TarInfo(name);info.size=len(b);t.addfile(info,io.BytesIO(b))
            (audit/'summary.json').write_text(json.dumps(dict(source_archive=str(p/'input.tar.gz'),reference_directory=str(p))))
            m.write_csv(audit/'target_FT10.csv',[dict(sample=str(i),FT10=10) for i in range(4)],['sample','FT10'])
            rows=[dict(chromosome='1',position=j+1,target_marker=f'v{j}',reference_marker=f'v{j}',
                reference_A1='A',reference_A2='C' if j<60 else 'T',status='direct_candidate' if j<60 else 'strand_ambiguous') for j in range(n)]
            m.write_csv(audit/'marker_compatibility.csv',rows,list(rows[0]))
            with contextlib.redirect_stdout(io.StringIO()):
                result=m.run(SimpleNamespace(audit=audit,output=p/'out',threshold=.99,identity_sites=50))
            marker=list(m.read_csv(p/'out/per_marker.csv'))
            self.assertEqual(marker[0]['target_missing'],'1')
            self.assertEqual(marker[1]['target_incompatible'],'1')
            self.assertEqual(marker[2]['swapped_concordance'],'1.0')
            self.assertEqual(result['groups']['direct_candidate']['paired_calls'],238)
            self.assertEqual(result['groups']['strand_ambiguous']['markers'],2)
            identities=list(m.read_csv(p/'out/identity_diagnostics.csv'))
            self.assertEqual(identities[0]['best_reference_ids'],'1')
            self.assertEqual(identities[0]['another_id_strictly_better'],'True')
            # Cross-pair counts must exclude both missing and incompatible calls.
            count,match=m.all_pairs(np.array([[0,-1,-2,2]]),np.array([[0,2,0,2]]))
            self.assertEqual(int(count[0,0]),2);self.assertEqual(int(match[0,0]),2)


if __name__=='__main__':unittest.main()
