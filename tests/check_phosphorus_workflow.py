"""Synthetic P31 cohort/export/alignment tests. No PLINK, GWAS or model training."""
import contextlib
import csv
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from arabidopsis_trait_cohort import checksum, source_cohort, validate_cohort
import export_arabidopsis_ld_gwas_panels as export
import prepare_atpoly_external_prediction as prepare
from arabidopsis_imputation_pilot import table


class PhosphorusChecks(unittest.TestCase):
    def test_subset_export_original_source_and_frozen_phenotypes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);sel=root/'selection';sel.mkdir();gw=root/'genome';gw.mkdir()
            audit=root/'audit';audit.mkdir();filtered=root/'filtered';filtered.mkdir()
            ids=[str(i) for i in range(16)];train=ids[2:];target=ids[:2]
            source=root/'source.csv';ty=root/'target.csv'
            table(source,[dict(IID=s,P31=10+int(s),n_observations=6) for s in train],['IID','P31','n_observations'])
            table(ty,[dict(sample=s,P31=1000*(int(s)+1)) for s in target],['sample','P31'])
            cohort=dict(trait='P31',train_ids=train,target_ids=target,source_phenotypes=str(source),
                source_sha256=checksum(source),target_phenotypes=str(ty),target_sha256=checksum(ty),phenotype_note='Synthetic P31')
            fam=root/'arabidopsis_1001.fam';bim=root/'arabidopsis_1001.bim';bed=root/'arabidopsis_1001.bed'
            fam.write_text(''.join(f'{s} {s} 0 0 0 -9\n' for s in ids))
            bim.write_text(''.join(f'{j} v{j} 0 1 A C\n' for j in range(1,6)))
            calls=np.array([[(i+j)%3 for i in range(16)] for j in range(1,6)])
            with bed.open('wb') as f:
                f.write(bytes([108,27,1]));code=[3,2,0]
                for row in calls:
                    f.write(bytes(sum(code[int(row[k+h])]<<(2*h) for h in range(4)) for k in range(0,16,4)))
            manifest=[dict(path=str(f),bytes=f.stat().st_size,mtime_ns=f.stat().st_mtime_ns) for f in (bed,bim,fam)]
            (audit/'summary.json').write_text(json.dumps(dict(reference_directory=str(root))))
            (filtered/'settings.json').write_text(json.dumps(dict(audit=str(audit))))
            roles=[dict(sample=s,role='target' if s in ids[:3] else 'reference') for s in ids]
            for j in range(1,6):
                part=gw/f'chr{j}';part.mkdir()
                table(part/'samples.csv',roles,['sample','role'])
                row=dict(chromosome=j,position=1,marker=f'v{j}',ref='C',alt='A',reference_af=.2,is_anchor=True)
                table(part/'variants.csv',[row],list(row))
                anchor=dict(chromosome=j,position=1,reference_marker=f'v{j}',reference_A1='A',reference_A2='C')
                table(part/'anchors_used.csv',[anchor],list(anchor))
                (part/'settings.json').write_text(json.dumps(dict(filtered_pilot=str(filtered),chromosome=str(j),start=1,end=3)))
                (part/'input_files.json').write_text(json.dumps(manifest))
                with gzip.open(part/'imputed.vcf.gz','wt') as f:
                    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t0\t1\t2\n')
                    f.write(f'{j}\t1\tv{j}\tC\tA\t.\tPASS\t.\tDS\t0.25\t1.75\t0.99\n')
            cfg=dict(genomewide=str(gw),trait='P31',cohort=cohort,train_ids=train,target_ids=target,
                     genotype_target_ids=ids[:3],min_dr2=.8,files=manifest)
            (sel/'settings.json').write_text(json.dumps(cfg))
            (sel/'selection_summary.json').write_text(json.dumps(dict(ld_pruned_snps=2,gwas_selected_snps=0)))
            (sel/'ld.snps').write_text('v5\nv1\n');(sel/'gwas.snps').write_text('')
            table(sel/'source_training_phenotypes.csv',[dict(sample=s,P31=10+int(s)) for s in train],['sample','P31'])
            # Selectors validate only source values and sample membership, not target labels.
            ty.rename(root/'hidden_target.csv')
            source_cohort(cohort,ids,ids[3:],ids[:3],{s:10+int(s) for s in train})
            (root/'hidden_target.csv').rename(ty)
            with contextlib.redirect_stdout(io.StringIO()):export.export_panel(sel,'ld')
            panel=sel/'ld_panel'
            with np.load(panel/'imputed_dosages.npz') as z:
                self.assertEqual(list(z['samples']),target)
                self.assertEqual(list(z['markers']),['v1','v5'])
                np.testing.assert_array_equal(z['dosage'],[[.25,.25],[1.75,1.75]])
            args=SimpleNamespace(imputation=panel,output=root/'inputs',source_phenotypes=source,min_dr2=.8,trait='P31')
            with contextlib.redirect_stdout(io.StringIO()):prepare.prepare(args)
            with (args.output/'phenotypes.csv').open() as f:ph=list(csv.DictReader(f))
            self.assertEqual(len(ph),16)
            self.assertEqual([float(r['P31']) for r in ph[-2:]],[1000,2000])
            with (args.output/'genotypes.tsv').open() as f:data=list(csv.reader(f,delimiter='\t'))
            source2=next(r for r in data[1:] if r[0]=='2')
            # Former FT10 target must use original BED, not its imputed 0.99 dosage.
            self.assertEqual([int(v) for v in source2[1:]],[calls[0,2],calls[4,2]])
            self.assertEqual(next(r['role'] for r in ph if r['sample']=='2'),'source_train')
            self.assertNotIn('FT10',ph[0])
            ty.write_text('sample,P31\n0,9\n1,10\n')
            args.output=root/'changed_target'
            with self.assertRaisesRegex(ValueError,'Target phenotype file changed'):prepare.prepare(args)
            with self.assertRaisesRegex(ValueError,'overlap'):
                validate_cohort(dict(cohort,target_ids=['2']))
            with self.assertRaisesRegex(ValueError,'not already imputed'):
                source_cohort(dict(cohort,target_ids=['missing']),ids,ids[3:],ids[:3],{s:10+int(s) for s in train})
            with self.assertRaisesRegex(ValueError,'imputation reference'):
                source_cohort(cohort,ids,ids,ids[:3],{s:10+int(s) for s in train})
            source.write_text(source.read_text().replace('12,6','999,6'))
            with self.assertRaisesRegex(ValueError,'Source phenotypes changed'):
                source_cohort(cohort,ids,ids[3:],ids[:3],{s:10+int(s) for s in train})


if __name__=='__main__':unittest.main()
