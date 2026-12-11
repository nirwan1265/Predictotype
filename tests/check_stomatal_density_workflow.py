"""Synthetic STOMATAL_DENSITY metadata/command checks. No genotypes, tools or model fitting."""
import contextlib
import csv
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import arabidopsis_stomatal_density as workflow
from arabidopsis_trait_cohort import load_cohort, source_cohort


class STOMATAL_DENSITYChecks(unittest.TestCase):
    def test_missing_negative_and_duplicate_guard(self):
        self.assertEqual(workflow.observations([
            dict(accession_id='a', phenotype_value=128.7),
            dict(accession_id='b', phenotype_value=None)]), {'a':128.7})
        for rows, message in [
            ([dict(accession_id='a', phenotype_value=-9)], 'Negative stomatal density'),
            ([dict(accession_id='a', phenotype_value=float('inf'))], 'Non-finite'),
            ([dict(accession_id='a', phenotype_value=128)]*2, 'Duplicate')]:
            with self.assertRaisesRegex(ValueError, message):
                workflow.observations(rows)

    def test_frozen_cohort_missing_targets_and_ld_only_commands(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);gw=root/'genomewide';(gw/'chr1').mkdir(parents=True)
            fam=root/'samples.fam';ids=[str(i) for i in range(35)]
            fam.write_text(''.join(f'{s} {s} 0 0 0 -9\n' for s in ids))
            with (gw/'chr1/samples.csv').open('w', newline='') as f:
                w=csv.DictWriter(f, fieldnames=['sample','role']);w.writeheader()
                w.writerows(dict(sample=s,role='target' if int(s)<3 else 'reference') for s in ids)
            raw=root/'values.json'
            raw.write_text(json.dumps([dict(accession_id=s,phenotype_value=100+int(s)/10)
                                       for s in ids if s!='2']))
            args=SimpleNamespace(audit_dir=root/'audit',values=raw,fam=fam,genomewide=gw)
            with contextlib.redirect_stdout(io.StringIO()):workflow.prepare(args)
            manifest=args.audit_dir/'STOMATAL_DENSITY_cohort.json';cohort=load_cohort(manifest)
            self.assertEqual(len(cohort['train_ids']),32)
            self.assertEqual(cohort['target_ids'],['0','1','2'])
            self.assertEqual(cohort['evaluation_ids'],['0','1'])
            target=Path(cohort['target_phenotypes']);original=target.read_text()
            with target.open() as f:rows=list(csv.DictReader(f))
            self.assertEqual([r['sample'] for r in rows],['0','1'])
            self.assertTrue(all(float(r['STOMATAL_DENSITY'])>=0 for r in rows))
            # Selection membership validation must not open target labels.
            target.unlink()
            source_cohort(cohort,ids,ids[3:],ids[:3],{s:100+int(s)/10 for s in ids[3:]})
            target.write_text(original)
            frozen=manifest.read_bytes()
            with contextlib.redirect_stdout(io.StringIO()):workflow.prepare(args)
            self.assertEqual(manifest.read_bytes(),frozen)
            common=['--audit-dir',str(args.audit_dir),'--selection-dir',str(root/'selection')]
            for stage in ('select','check-tools'):
                with patch.object(sys,'argv',['arabidopsis_stomatal_density.py',stage]+common), \
                     patch.object(workflow.subprocess,'run') as run:
                    workflow.main()
                command=run.call_args.args[0]
                self.assertIn('--ld-only',command)
                if stage=='select':self.assertIn(str(manifest.resolve()),command)
            sel=root/'selection';sel.mkdir()
            (sel/'settings.json').write_text(json.dumps(dict(trait='STOMATAL_DENSITY',selection_arms=['ld'])))
            with patch.object(sys,'argv',['arabidopsis_stomatal_density.py','export']+common), \
                 patch.object(workflow.subprocess,'run') as run:
                workflow.main()
            self.assertEqual(run.call_args.args[0][-2:],['--arms','ld'])
            # A changed cached observation cannot silently replace a frozen cohort.
            cached=args.audit_dir/'arapheno_748_values.json'
            changed=json.loads(cached.read_text());changed[-1]['phenotype_value']=200
            cached.write_text(json.dumps(changed))
            with self.assertRaisesRegex(ValueError,'Frozen STOMATAL_DENSITY cohort changed'):
                workflow.prepare(args)
            self.assertEqual(manifest.read_bytes(),frozen)


if __name__=='__main__':unittest.main()
