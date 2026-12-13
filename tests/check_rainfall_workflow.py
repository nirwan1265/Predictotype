"""Synthetic geography/fold and LD-only orchestration checks. No real analyses."""
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import arabidopsis_rainfall as rain
import arabidopsis_ld_gwas_selection as selection
from arabidopsis_trait_cohort import checksum,validate_cohort


def row(s,lon,lat=20,cell=None,block=None,value=500):
    return dict(sample_id=s,lon=str(lon),lat=str(lat),rainfall_cell=cell or s,
                geo_block=block or s,BIO12=str(value),coordinate_valid='TRUE')


class RainfallChecks(unittest.TestCase):
    def test_prepare_freezes_metadata_and_never_calls_selection(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);gw=root/'genome';(gw/'chr1').mkdir(parents=True)
            train=[row(f's{i}',-170+i*5,lat=30+(i%4)) for i in range(60)]
            target=[row(f't{i}',-140+i*25,lat=-50) for i in range(10)]
            rows=train+target
            roles=[dict(sample=r['sample_id'],role='reference') for r in train]+[
                dict(sample=r['sample_id'],role='target') for r in target]+[dict(sample='unknown',role='target')]
            rain.table(gw/'chr1/samples.csv',roles,['sample','role'])
            fam=root/'source.fam';fam.write_text(''.join(f"{r['sample_id']} {r['sample_id']} 0 0 0 -9\n" for r in rows))
            raster=root/'raster';raster.write_text('synthetic-raster-placeholder')
            geo=root/'geo.csv';geo.write_text('synthetic-coordinate-placeholder')
            args=SimpleNamespace(audit_dir=root/'audit',genomewide=gw,fam=fam,raster=raster,
                                 geolocations=geo,buffer_km=50,block_km=200,rscript=None)
            def extract(cmd,**kwargs):
                self.assertIn('extract_arabidopsis_rainfall.R',cmd[2])
                rain.table(Path(cmd[5]),rows,list(rows[0]))
                return SimpleNamespace(returncode=0)
            with patch.object(selection,'resolve_tool',return_value=('fake-R',[])),patch.object(rain.subprocess,'run',side_effect=extract):
                rain.prepare(args)
                manifest=rain.load_cohort(args.audit_dir/'BIO12_cohort.json')
                self.assertEqual(len(manifest['train_ids']),60)
                self.assertEqual(len(manifest['evaluation_ids']),10)
                self.assertNotIn('unknown',manifest['evaluation_ids'])
                self.assertEqual(checksum(manifest['source_phenotypes']),manifest['source_sha256'])
                rain.prepare(args)  # Identical metadata is idempotent.
                raster.write_text('changed-input')
                with self.assertRaisesRegex(ValueError,'Frozen'):rain.prepare(args)

    def test_geographic_exclusion_and_group_folds(self):
        rows=[row(f's{i}',-170+i*5,lat=30+(i%4)) for i in range(60)]
        rows += [row('target',0,cell='target_cell'),row('target2',150),
                 row('same_cell',40,cell='target_cell'),row('near',.1),row('far',5)]
        extra=[f'target_extra{i}' for i in range(8)]
        rows += [row(s,-140+i*30,lat=-50) for i,s in enumerate(extra)]
        targets=['target','target2','unknown']+extra
        rows[0]['rainfall_cell']=rows[1]['rainfall_cell']='shared_cell'
        rows[1]['geo_block']=rows[2]['geo_block']='shared_block'
        ids=[r['sample_id'] for r in rows]
        geo,train,evaluation,groups,folds,audit=rain.build_cohort(rows,ids,targets,50)
        reasons={r['sample']:r['reason'] for r in audit}
        self.assertEqual(reasons['target'],'target_id')
        self.assertEqual(reasons['same_cell'],'shared_target_raster_cell')
        self.assertEqual(reasons['near'],'within_target_buffer')
        self.assertEqual(reasons['far'],'kept')
        self.assertEqual(evaluation,sorted(['target','target2']+extra))
        self.assertEqual(len({folds[s] for s in ('s0','s1','s2')}),1)
        # Group assignments do not depend on rainfall values or input order.
        altered={s:dict(r,BIO12='9999') for s,r in reversed(list(train.items()))}
        self.assertEqual((groups,folds),rain.geographic_folds(altered))
        c=dict(trait='BIO12',train_ids=list(train),target_ids=targets,
               evaluation_ids=evaluation,source_groups=groups,source_foldid=folds)
        validate_cohort(c)
        broken=dict(folds);broken['s1']=folds['s1']%5+1
        with self.assertRaisesRegex(ValueError,'crosses'):validate_cohort(dict(c,source_foldid=broken))
        self.assertLess(rain.distance_km(row('a',179.9),row('b',-179.9)),25)

    def test_ld_only_does_not_launch_r_pca_or_gwas(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);gw=root/'genome';gw.mkdir();out=root/'selection';out.mkdir()
            audit=root/'audit';audit.mkdir();filtered=root/'filtered';filtered.mkdir()
            ids=[f's{i}' for i in range(15)];targets=['t1','t2']
            prefix=root/'arabidopsis_1001'
            prefix.with_suffix('.fam').write_text(''.join(f'{s} {s} 0 0 0 -9\n' for s in ids))
            prefix.with_suffix('.bim').write_text('1 v1 0 1 A C\n1 v2 0 2 A C\n')
            prefix.with_suffix('.bed').write_bytes(b'fake-not-read')
            manifest=[dict(path=str(prefix.with_suffix('.'+ext)),bytes=prefix.with_suffix('.'+ext).stat().st_size,
                           mtime_ns=prefix.with_suffix('.'+ext).stat().st_mtime_ns) for ext in ('bed','bim','fam')]
            (audit/'summary.json').write_text(json.dumps(dict(reference_directory=str(root))))
            (filtered/'settings.json').write_text(json.dumps(dict(audit=str(audit))))
            (gw/'genomewide_counts.json').write_text('{}')
            for c in '12345':
                part=gw/f'chr{c}';part.mkdir()
                (part/'complete.json').write_text('{}');(part/'imputed.vcf.gz').write_bytes(b'not-read')
                rain.table(part/'samples.csv',[dict(sample=s,role='reference') for s in ids]+
                           [dict(sample=s,role='target') for s in targets],['sample','role'])
                (part/'settings.json').write_text(json.dumps(dict(filtered_pilot=str(filtered))))
                (part/'input_files.json').write_text(json.dumps(manifest))
            source=root/'source.csv';rain.table(source,[dict(IID=s,BIO12=500+i) for i,s in enumerate(ids)],['IID','BIO12'])
            cohort=dict(trait='BIO12',train_ids=ids,target_ids=targets,evaluation_ids=targets,
                source_phenotypes=str(source),source_sha256=checksum(source),
                source_groups={s:s for s in ids},source_foldid={s:i%5+1 for i,s in enumerate(ids)})
            cp=root/'cohort.json';cp.write_text(json.dumps(cohort))
            (out/'quality_pool.snps').write_text('v1\nv2\n')
            (out/'quality_pool.done.json').write_text('{"n_markers":2}')
            stages=[]
            def stage(folder,name,cmd,expected,threads):
                stages.append(name)
                self.assertNotIn(name,['pca','gwas'])
                for f in map(Path,expected):
                    if f.suffix=='.fam':f.write_text(''.join(f'{s} {s} 0 0 0 {500+i}\n' for i,s in enumerate(ids)))
                    elif f.suffix=='.bim':f.write_text(prefix.with_suffix('.bim').read_text())
                    elif f.name.endswith('.prune.in'):f.write_text('v1\nv2\n')
                    else:f.write_bytes(b'fake')
            def run(cmd,**kwargs):
                self.assertEqual(cmd,['fake-plink','--version'])
                return SimpleNamespace(stdout='PLINK v1.90 fake',returncode=0)
            argv=['script','--ld-only','--cohort',str(cp),'--source-phenotypes',str(source),
                  '--genomewide',str(gw),'--output',str(out)]
            with patch.object(sys,'argv',argv),patch.object(selection,'resolve_tool',side_effect=lambda name,arg:('fake-plink' if name=='plink' else None,[])),patch.object(selection,'stage',side_effect=stage),patch.object(selection.subprocess,'run',side_effect=run):
                selection.main()
            self.assertEqual(stages,['source_qc','ld_prune','ld_dataset'])
            result=json.loads((out/'selection_summary.json').read_text())
            self.assertFalse(result['gwas_run']);self.assertIsNone(result['gwas_selected_snps'])
            self.assertFalse((out/'gwas.snps').exists())
            self.assertEqual((out/'ld.snps').read_text(),'v1\nv2\n')


if __name__=='__main__':unittest.main()
