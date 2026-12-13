"""BIO12 rainfall: geographic cohort preparation, LD-only selection, then export.

No model fitting or target GWAS is launched by these stages. Run from the repo.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from arabidopsis_imputation_pilot import BASE
from arabidopsis_trait_cohort import checksum, load_cohort, source_cohort, validate_cohort

SCRIPTS = Path(__file__).resolve().parent


def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def table(path, rows, fields):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        w.writeheader();w.writerows(rows)


def number(value):
    try:
        v=float(value)
        return v if math.isfinite(v) else None
    except (TypeError,ValueError):
        return None


def valid_coordinate(r):
    return (r is not None and str(r['coordinate_valid']).lower()=='true' and
            number(r['lon']) is not None and number(r['lat']) is not None and
            abs(float(r['lon']))<=180 and abs(float(r['lat']))<=90)


def distance_km(a,b):
    lat1,lat2=math.radians(float(a['lat'])),math.radians(float(b['lat']))
    dl=math.radians(float(b['lon'])-float(a['lon']))
    q=math.sin((lat2-lat1)/2)**2+math.cos(lat1)*math.cos(lat2)*math.sin(dl/2)**2
    return 6371.0088*2*math.asin(math.sqrt(min(1,max(0,q))))


def geographic_folds(rows):
    """Union spatial blocks AND raster cells, then assign whole components to folds.

    Sorting hashes and balancing sample counts are independent of rainfall values.
    Adjacent distinct groups can still be nearby: these are block, not buffered, CV.
    """
    parents={s:s for s in rows}
    def find(s):
        while parents[s]!=s:
            parents[s]=parents[parents[s]];s=parents[s]
        return s
    seen={}
    for s,r in sorted(rows.items()):
        for key in [('block',r['geo_block']),('cell',r['rainfall_cell'])]:
            if key[1] in ('','NA',None):raise ValueError('Missing geographic group/cell')
            if key in seen:
                x,y=find(s),find(seen[key]);parents[max(x,y)]=min(x,y)
            else:seen[key]=s
    groups={s:find(s) for s in rows}
    members={g:[s for s in rows if groups[s]==g] for g in set(groups.values())}
    if len(members)<5:raise ValueError('Need at least five independent geographic groups')
    order=sorted(members,key=lambda g:(-len(members[g]),hashlib.sha256(('123:'+g).encode()).hexdigest()))
    counts={i:0 for i in range(1,6)};folds={}
    for g in order:
        fold=min(counts,key=lambda i:(counts[i],i))
        for s in members[g]:folds[s]=fold
        counts[fold]+=len(members[g])
    if min(counts.values())<2 or len(rows)-counts[1]<10:
        raise ValueError('Insufficient source samples for grouped validation')
    return groups,folds


def build_cohort(rows,fam_ids,target_ids,buffer_km):
    if len(fam_ids)!=len(set(fam_ids)) or len(target_ids)!=len(set(target_ids)):
        raise ValueError('Duplicate genotype IDs')
    geo={r['sample_id']:r for r in rows}
    if len(geo)!=len(rows):raise ValueError('Duplicate environmental IDs')
    target=set(target_ids)
    located={s:geo[s] for s in target if valid_coordinate(geo.get(s))}
    if len(located)<2:raise ValueError('Insufficient located targets for geographic exclusion')
    cells={r['rainfall_cell'] for r in located.values() if r['rainfall_cell'] not in ('','NA')}
    training={};audit=[]
    for s in sorted(fam_ids):
        r=geo.get(s);nearest=None
        if s in target:reason='target_id'
        elif not valid_coordinate(r):reason='missing_or_unaccepted_coordinate'
        elif number(r['BIO12']) is None:reason='missing_rainfall'
        elif float(r['BIO12'])<0:raise ValueError('Negative rainfall')
        else:
            nearest=min(distance_km(r,t) for t in located.values())
            if r['rainfall_cell'] in cells:reason='shared_target_raster_cell'
            elif nearest<=buffer_km:reason='within_target_buffer'
            else:reason='kept';training[s]=r
        audit.append(dict(sample=s,reason=reason,nearest_known_target_km='' if nearest is None else nearest))
    evaluation=sorted(s for s,r in located.items() if number(r['BIO12']) is not None)
    if len(training)<30 or len(evaluation)<10:raise ValueError('Too few geographically separated samples')
    groups,folds=geographic_folds(training)
    return geo,training,evaluation,groups,folds,audit


def prepare(a):
    from arabidopsis_ld_gwas_selection import resolve_tool
    rscript,_=resolve_tool('Rscript',a.rscript)
    if not rscript:raise ValueError('Rscript missing; set --rscript')
    root=a.audit_dir.resolve();root.mkdir(parents=True,exist_ok=True)
    roles=read(a.genomewide/'chr1/samples.csv')
    target=sorted(r['sample'] for r in roles if r['role']=='target')
    reference={r['sample'] for r in roles if r['role']=='reference'}
    fam_ids=[r.split()[1] for r in a.fam.read_text().splitlines()]
    with tempfile.TemporaryDirectory(prefix='rainfall-',dir=root) as temp:
        tmp=Path(temp);extracted=tmp/'extracted_BIO12.csv'
        subprocess.run([rscript,'--vanilla',str(SCRIPTS/'extract_arabidopsis_rainfall.R'),
            str(a.geolocations.resolve()),str(a.raster.resolve()),str(extracted),str(a.block_km)],check=True)
        geo,train,evaluation,groups,folds,audit=build_cohort(read(extracted),fam_ids,target,a.buffer_km)
        source=root/'source_BIO12_training.csv';ty=root/'target_BIO12_extracted.csv'
        table(tmp/source.name,[dict(IID=s,BIO12=train[s]['BIO12']) for s in sorted(train)],['IID','BIO12'])
        table(tmp/ty.name,[dict(sample=s,BIO12=geo[s]['BIO12']) for s in evaluation],['sample','BIO12'])
        table(tmp/'source_exclusion_audit.csv',audit,['sample','reason','nearest_known_target_km'])
        target_geo=[]
        for s in target:
            r=geo.get(s,{})
            target_geo.append(dict(sample=s,lon=r.get('lon','NA'),lat=r.get('lat','NA'),
                rainfall_cell=r.get('rainfall_cell','NA'),coordinate_valid=valid_coordinate(geo.get(s)),
                BIO12=r.get('BIO12','NA')))
        table(tmp/'target_geography.csv',target_geo,list(target_geo[0]))
        table(tmp/'source_geographic_folds.csv',[dict(sample=s,group=groups[s],fold=folds[s],
            rainfall_cell=train[s]['rainfall_cell'],geo_block=train[s]['geo_block']) for s in sorted(train)],
            ['sample','group','fold','rainfall_cell','geo_block'])
        cohort=dict(trait='BIO12',train_ids=sorted(train),target_ids=target,evaluation_ids=evaluation,
            source_phenotypes=str(source),source_sha256=checksum(tmp/source.name),
            target_phenotypes=str(ty),target_sha256=checksum(tmp/ty.name),
            target_geography=str(root/'target_geography.csv'),target_geography_sha256=checksum(tmp/'target_geography.csv'),
            source_groups=groups,source_foldid=folds,geographic_buffer_km=a.buffer_km,block_km=a.block_km,
            known_target_coordinate_ids=sorted(s for s in target if valid_coordinate(geo.get(s))),
            raster=str(a.raster.resolve()),raster_sha256=checksum(a.raster),
            geolocations=str(a.geolocations.resolve()),geolocations_sha256=checksum(a.geolocations),
            extraction_code_sha256=checksum(SCRIPTS/'extract_arabidopsis_rainfall.R'),
            cohort_code_sha256=checksum(__file__),
            phenotype_note='WorldClim 2.1 BIO12 annual precipitation (mm/year), 1970-2000 baseline. Raster-estimated environment of origin, not measured plant performance. Source excludes known target rainfall cells and a geographic buffer. Unknown target coordinates cannot be geographically excluded.',
            association_policy=dict(model='rrblup',primary_outcome='extracted_rainfall',
                primary_sampling='One accession per rainfall cell, lowest lexicographic ID; chosen without outcome values.',
                n_pcs=3,min_maf=.01,marker_scope='Source-LD prediction panel only; not a full dense-genome scan.',
                predicted_outcome='Exploratory mapping of a genotype-derived score; not independent validation of adaptation.'))
        validate_cohort(cohort)
        manifest=root/'BIO12_cohort.json'
        if manifest.exists() and json.loads(manifest.read_text())!=cohort:
            raise ValueError('Frozen rainfall cohort/settings changed; use new --audit-dir and --selection-dir')
        if not set(target).isdisjoint(reference):raise ValueError('Target/imputation reference overlap')
        for f in tmp.iterdir():shutil.copy2(f,root/f.name)
        source_cohort(cohort,fam_ids,reference,target,{s:float(r['BIO12']) for s,r in train.items()})
        manifest.write_text(json.dumps(cohort,indent=2)+'\n')
        report=dict(trait='BIO12',units='mm/year',source_train=len(train),prediction_targets=len(target),
            evaluated_targets=len(evaluation),unknown_rainfall_targets=len(target)-len(evaluation),
            evaluated_rainfall_cells=len({geo[s]['rainfall_cell'] for s in evaluation}),
            targets_with_coordinates=len(cohort['known_target_coordinate_ids']),
            source_groups=len(set(groups.values())),source_fold_sizes={i:list(folds.values()).count(i) for i in range(1,6)},
            source_exclusion_counts={k:sum(r['reason']==k for r in audit) for k in sorted({r['reason'] for r in audit})},
            buffer_km=a.buffer_km,block_km=a.block_km,manifest=str(manifest),
            limitations=['Geographic exclusion only possible for known target coordinates.',
                'Nearby but distinct source validation blocks may touch; internal CV is blocked, not buffered.',
                'Genotype imputation reuses the existing reference, including geographically excluded source accessions; their rainfall labels are not fitted.',
                'Raw coordinates may represent villages; coordinate precision and alias/near-duplicate uncertainty remain.'])
        (root/'cohort_summary.json').write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(report,indent=2))
        print('Environmental extraction/cohort preparation only. No QC, LD, models or GWAS run.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['prepare','select','export','check-tools'])
    p.add_argument('--audit-dir',type=Path,default=BASE/'rainfall-geographic-audit')
    p.add_argument('--selection-dir',type=Path,default=BASE/'atpoly-rainfall-ld')
    p.add_argument('--genomewide',type=Path,default=BASE/'atpoly-genomewide-imputation')
    p.add_argument('--fam',type=Path,default=BASE/'arabidopsis_1001.fam')
    p.add_argument('--geolocations',type=Path,default=Path.home()/'Documents/Github/Landadapt/data/geoloc/all_species_geoloc.csv')
    p.add_argument('--raster',type=Path,default=Path.home()/'Documents/Github/Landadapt/data/WorldClim/cache/climate/wc2.1_10m/wc2.1_10m_bio_12.tif')
    p.add_argument('--buffer-km',type=float,default=50)
    p.add_argument('--block-km',type=float,default=200)
    p.add_argument('--plink');p.add_argument('--rscript');p.add_argument('--threads',type=int,default=2)
    a=p.parse_args()
    if not math.isfinite(a.buffer_km) or a.buffer_km<=0 or not math.isfinite(a.block_km) or a.block_km<=0 or a.threads<1:
        p.error('Buffer, block size and threads must be positive')
    if a.stage=='prepare':prepare(a);return
    if a.stage=='check-tools':
        command=[sys.executable,str(SCRIPTS/'arabidopsis_ld_gwas_selection.py'),'--ld-only','--check-tools']
    elif a.stage=='select':
        manifest=a.audit_dir.resolve()/'BIO12_cohort.json';cohort=load_cohort(manifest)
        command=[sys.executable,str(SCRIPTS/'arabidopsis_ld_gwas_selection.py'),'--ld-only',
            '--cohort',str(manifest),'--source-phenotypes',cohort['source_phenotypes'],
            '--genomewide',str(a.genomewide.resolve()),'--output',str(a.selection_dir.resolve()),'--threads',str(a.threads)]
    else:
        cfg=json.loads((a.selection_dir/'settings.json').read_text())
        if cfg.get('trait')!='BIO12' or cfg.get('selection_arms')!=['ld']:raise ValueError('Expected rainfall LD-only selection')
        command=[sys.executable,str(SCRIPTS/'export_arabidopsis_ld_gwas_panels.py'),
                 '--selection-dir',str(a.selection_dir.resolve()),'--arms','ld']
    if a.stage in ('check-tools','select'):
        for flag,value in [('--plink',a.plink),('--rscript',a.rscript)]:
            if value:command.extend([flag,value])
    subprocess.run(command,check=True)


if __name__=='__main__':main()
