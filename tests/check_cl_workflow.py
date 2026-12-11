"""Synthetic CL cohort/export/alignment tests. No PLINK, GWAS or model training."""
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


class CLChecks(unittest.TestCase):
    def test_subset_export_original_source_and_frozen_phenotypes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);sel=root/'selection';sel.mkdir();gw=root/'genome';gw.mkdir()
            audit=root/'audit';audit.mkdir();filtered=root/'filtered';filtered.mkdir()
            ids=[str(i) for i in range(16)];train=ids[3:];target=ids[:3]
            source=root/'source.csv';ty=root/'target.csv'
            table(source,[dict(IID=s,CL=10+int(s),n_observations=6) for s in train],['IID','CL','n_observations'])
            table(ty,[dict(sample=s,CL=1000*(int(s)+1)) for s in target[:2]],['sample','CL'])
            cohort=dict(trait='CL',train_ids=train,target_ids=target,evaluation_ids=target[:2],source_phenotypes=str(source),
                source_sha256=checksum(source),target_phenotypes=str(ty),target_sha256=checksum(ty),phenotype_note='Synthetic CL')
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
            roles=[dict(sample=s,role='target' if s in ids[:4] else 'reference') for s in ids]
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
                    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t0\t1\t2\t3\n')
                    f.write(f'{j}\t1\tv{j}\tC\tA\t.\tPASS\t.\tDS\t0.25\t1.75\t0.5\t0.99\n')
            cfg=dict(genomewide=str(gw),trait='CL',cohort=cohort,train_ids=train,target_ids=target,
                     genotype_target_ids=ids[:4],min_dr2=.8,files=manifest)
            (sel/'settings.json').write_text(json.dumps(cfg))
            (sel/'selection_summary.json').write_text(json.dumps(dict(ld_pruned_snps=2,gwas_selected_snps=0)))
            (sel/'ld.snps').write_text('v5\nv1\n');(sel/'gwas.snps').write_text('')
            table(sel/'source_training_phenotypes.csv',[dict(sample=s,CL=10+int(s)) for s in train],['sample','CL'])
            # Selectors validate only source values and sample membership, not target labels.
            ty.rename(root/'hidden_target.csv')
            source_cohort(cohort,ids,ids[4:],ids[:4],{s:10+int(s) for s in train})
            (root/'hidden_target.csv').rename(ty)
            with contextlib.redirect_stdout(io.StringIO()):export.export_panel(sel,'ld')
            panel=sel/'ld_panel'
            with np.load(panel/'imputed_dosages.npz') as z:
                self.assertEqual(list(z['samples']),target)
                self.assertEqual(list(z['markers']),['v1','v5'])
                np.testing.assert_array_equal(z['dosage'],[[.25,.25],[1.75,1.75],[.5,.5]])
            args=SimpleNamespace(imputation=panel,output=root/'inputs',source_phenotypes=source,min_dr2=.8,trait='CL')
            with contextlib.redirect_stdout(io.StringIO()):prepare.prepare(args)
            with (args.output/'phenotypes.csv').open() as f:ph=list(csv.DictReader(f))
            self.assertEqual(len(ph),16)
            self.assertEqual([float(r['CL']) for r in ph[-3:-1]],[1000,2000])
            with (args.output/'genotypes.tsv').open() as f:data=list(csv.reader(f,delimiter='\t'))
            source2=next(r for r in data[1:] if r[0]=='3')
            # Former FT10 target must use original BED, not its imputed 0.99 dosage.
            self.assertEqual([int(v) for v in source2[1:]],[calls[0,3],calls[4,3]])
            self.assertEqual(next(r['role'] for r in ph if r['sample']=='3'),'source_train')
            self.assertNotIn('FT10',ph[0])
            self.assertEqual(ph[-1]['sample'],'2')
            self.assertEqual(ph[-1]['CL'],'NA')
            ty.write_text('sample,CL\n0,9\n1,10\n')
            args.output=root/'changed_target'
            with self.assertRaisesRegex(ValueError,'Target phenotype file changed'):prepare.prepare(args)
            with self.assertRaisesRegex(ValueError,'overlap'):
                validate_cohort(dict(cohort,target_ids=['3']))
            with self.assertRaisesRegex(ValueError,'not already imputed'):
                source_cohort(dict(cohort,target_ids=['missing','0','1']),ids,ids[4:],ids[:4],{s:10+int(s) for s in train})
            with self.assertRaisesRegex(ValueError,'imputation reference'):
                source_cohort(cohort,ids,ids,ids[:4],{s:10+int(s) for s in train})
            source.write_text(source.read_text().replace('13,6','999,6'))
            with self.assertRaisesRegex(ValueError,'Source phenotypes changed'):
                source_cohort(cohort,ids,ids[4:],ids[:4],{s:10+int(s) for s in train})


if __name__=='__main__':unittest.main()
