"""Archive all sorghum lipid GWAS summaries, significant hits and score inputs.

Full all-SNP association files are indexed, not added to Git. No fitting/scans.
"""
import argparse
from collections import defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def rows(path):
    with Path(path).open() as f:return list(csv.DictReader(f))


def checksum(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with Path(path).open('rb') as f:
        for data in iter(lambda:f.read(1048576),b''):h.update(data)
    return h.hexdigest()


def write_csv(path,data):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)


@contextmanager
def zipped(path,text=False):
    with Path(path).open('wb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw,mode='wb',compresslevel=9,mtime=0) as z:
            if text:
                with io.TextIOWrapper(z,encoding='utf-8',newline='') as stream:yield stream
            else:yield z


def prepare(a):
    root=a.root.resolve();out=a.output
    if out.exists():raise FileExistsError('Keep existing transfer manifest')
    status=json.loads((root/'gwas_status.json').read_text())
    if not status['complete'] or status['recorded_scans']!=2754:raise ValueError('GWAS run incomplete')
    manifest=json.loads((root/'manifest.json').read_text());tasks=rows(root/'tasks.csv')
    inventory=[];members=set();signature=checksum(root/'manifest.json','md5')
    for t in tasks:
        folder=root/'batches'/t['task'];done=json.loads((folder/'complete.json').read_text())
        if done['manifest_md5']!=signature:raise ValueError('Stale batch')
        for name,key in (('scan_summary.csv','summary_md5'),('output_inventory.csv','inventory_md5')):
            if checksum(folder/name,'md5')!=done[key]:raise ValueError('Batch metadata changed')
        for r in rows(folder/'output_inventory.csv'):
            relative=str((folder/r['file']).relative_to(root))
            if '..' in Path(relative).parts:raise ValueError('Unexpected relative path')
            full=Path(relative).name=='associations.tsv.gz'
            inventory.append(dict(condition=t['condition'],model=t['model'],task=t['task'],
                relative_path=relative,bytes=int(r['bytes']),md5=r['md5'],included_in_transfer=not full))
            if not full:members.add(relative)
        members.add(str((folder/'complete.json').relative_to(root)))
        members.add(str((folder/'output_inventory.csv').relative_to(root)))
    for name in ('gwas_summary.csv','gwas_status.json','design.json','manifest.json','outcomes.csv','tasks.csv','sample_ids.json','markers.csv','prediction_sources.csv'):
        members.add(name)
    if (root/'resources').exists():members.update(str(p.relative_to(root)) for p in (root/'resources').iterdir() if p.is_file())
    members.update(str(p.relative_to(root)) for p in (root/'code').iterdir() if p.is_file())
    for entry in manifest['phenotypes']:
        path=root/'inputs'/entry['file']
        if checksum(path)!=entry['sha256']:raise ValueError('Predicted score input changed')
        members.add(str(path.relative_to(root)))
    if sum(Path(r['relative_path']).name=='associations.tsv.gz' for r in inventory)!=2754:raise ValueError('Missing full scans')
    out.mkdir();write_csv(out/'source_files.csv',inventory)
    (out/'transfer_files.txt').write_text(''.join(x+'\n' for x in sorted(members)))
    (out/'transfer_design.json').write_text(json.dumps(dict(remote_root=str(root),planned_scans=2754,
        source_manifest_sha256=checksum(root/'manifest.json'),
        full_association_files=2754,full_association_bytes=sum(r['bytes'] for r in inventory if not r['included_in_transfer']),
        full_checksums_origin='Original batch inventories validated by completed GWAS report; full files are not copied by this export',
        score_inputs='Genotype-derived landrace predictions only; no measured SAP lipid phenotypes'),indent=2)+'\n')
    print((out/'transfer_design.json').read_text())


def pack(a):
    source=a.root;transfer=a.transfer;out=a.output
    if out.exists():raise FileExistsError('Keep existing paper archive')
    meta=json.loads((transfer/'transfer_design.json').read_text())
    if checksum(source/'manifest.json')!=meta['source_manifest_sha256']:raise ValueError('Run manifest changed in transfer')
    inventory=rows(transfer/'source_files.csv');out.mkdir(parents=True)
    for r in inventory:
        if r['included_in_transfer']=='True':
            p=source/r['relative_path']
            if p.stat().st_size!=int(r['bytes']) or checksum(p,'md5')!=r['md5']:raise ValueError('Changed source output: '+r['relative_path'])
    full=[r for r in inventory if Path(r['relative_path']).name=='associations.tsv.gz']
    write_csv(out/'full_association_files.csv',full)
    shutil.copy2(transfer/'transfer_design.json',out/'remote_archive.json')
    for rel,digest in json.loads((source/'manifest.json').read_text())['frozen_files'].items():
        if checksum(source/rel)!=digest:raise ValueError('Frozen run input changed: '+rel)
    for name in ('gwas_summary.csv','gwas_status.json','design.json','manifest.json','outcomes.csv','tasks.csv','sample_ids.json','prediction_sources.csv'):
        shutil.copy2(source/name,out/name)
    shutil.copytree(source/'code',out/'run_code')
    if (source/'resources').exists():shutil.copytree(source/'resources',out/'resources')
    for folder in ('primary_hits','within_scan_fdr_hits','predicted_scores','batch_metadata'):(out/folder).mkdir()
    for t in rows(source/'tasks.csv'):
        folder=source/'batches'/t['task'];target=out/'batch_metadata'/t['task'];target.mkdir()
        for name in ('scan_summary.csv','details.json','complete.json','output_inventory.csv'):shutil.copy2(folder/name,target/name)
    with (source/'markers.csv').open('rb') as f,zipped(out/'markers.csv.gz') as z:shutil.copyfileobj(f,z)
    m=json.loads((source/'manifest.json').read_text());score_index=[]
    for spec in m['phenotypes']:
        path=source/'inputs'/spec['file']
        if checksum(path)!=spec['sha256'] or path.stat().st_size!=m['n']*m['outcomes']*8:raise ValueError('Score matrix differs')
        dest=out/'predicted_scores'/(path.name+'.gz')
        with path.open('rb') as f,zipped(dest) as z:shutil.copyfileobj(f,z)
        score_index.append(dict(condition=spec['condition'],model=spec['model'],file=str(dest.relative_to(out)),
            n_samples=m['n'],n_outcomes=m['outcomes'],encoding='little-endian float64; outcome-major, sample-minor',
            uncompressed_sha256=spec['sha256'],gzip_sha256=checksum(dest)))
    write_csv(out/'predicted_score_index.csv',score_index)
    scans=rows(source/'gwas_summary.csv');catalog={r['outcome']:r for r in rows(source/'outcomes.csv')}
    if len(scans)!=2754 or len(catalog)!=153 or len(score_index)!=18:raise ValueError('Incomplete scan or score universe')
    lookup={}
    for t in rows(source/'tasks.csv'):
        for r in rows(source/'batches'/t['task']/'scan_summary.csv'):
            lookup[(r['condition'],r['model'],r['outcome'])]=source/'batches'/t['task']/r['outcome']
    groups=defaultdict(list)
    for r in scans:groups[(r['condition'],r['model'])].append(r)
    totals=defaultdict(int);outputs=[]
    for (condition,model),group in sorted(groups.items()):
        for folder,filename,countkey,threshold in (
            ('primary_hits','batch_primary_hits.tsv.gz','batch_primary_hits','p_bonferroni_batch'),
            ('within_scan_fdr_hits','within_scan_fdr_hits.tsv.gz','within_scan_fdr_hits','q_bh_scan')):
            dest=out/folder/(condition+'_'+model+'.tsv.gz');total=0
            with zipped(dest,text=True) as z:
                writer=None
                for scan in group:
                    path=lookup[(condition,model,scan['outcome'])]/filename
                    with gzip.open(path,'rt') as f:
                        reader=csv.DictReader(f,delimiter='\t')
                        if writer is None:
                            fields=['condition','model','outcome','kind','numerator','denominator',*reader.fieldnames]
                            writer=csv.DictWriter(z,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader()
                        count=0;spec=catalog[scan['outcome']]
                        for hit in reader:
                            if not float(hit[threshold])<.05:raise ValueError('Unexpected hit threshold')
                            writer.writerow(dict(condition=condition,model=model,outcome=scan['outcome'],
                                **{k:spec[k] for k in ('kind','numerator','denominator')},**hit));count+=1
                        if count!=int(scan[countkey]):raise ValueError('Hit count differs')
                        total+=count
            totals[folder]+=total
            outputs.append(dict(condition=condition,model=model,type=folder,file=str(dest.relative_to(out)),rows=total,bytes=dest.stat().st_size,sha256=checksum(dest)))
    write_csv(out/'hit_file_index.csv',outputs)
    complete=dict(complete=True,planned_scans=2754,scans_in_summary=len(scans),
        included_all_17_sums_and_136_ratios=True,primary_marker_scan_associations=totals['primary_hits'],
        within_scan_fdr_marker_scan_associations=totals['within_scan_fdr_hits'],predicted_score_matrices=len(score_index),
        full_association_bytes=meta['full_association_bytes'],full_all_snp_files_in_git=False,
        script_sha256=checksum(Path(__file__)),source_manifest_sha256=meta['source_manifest_sha256'],
        files={str(p.relative_to(out)):dict(bytes=p.stat().st_size,sha256=checksum(p)) for p in out.rglob('*') if p.is_file()})
    if any(v['bytes']>=100*1024*1024 for v in complete['files'].values()):raise ValueError('An output exceeds the regular Git file limit')
    (out/'archive_complete.json').write_text(json.dumps(complete,indent=2)+'\n')
    print(json.dumps({k:v for k,v in complete.items() if k!='files'},indent=2))


def fetch(a):
    meta=json.loads((a.root/'remote_archive.json').read_text());entries=rows(a.root/'full_association_files.csv')
    if a.kind=='sums':entries=[r for r in entries if Path(r['relative_path']).parent.name.startswith('sum_')]
    dest=a.output;dest.mkdir(parents=True,exist_ok=True)
    need=sum(int(r['bytes']) for r in entries if not (dest/r['relative_path']).exists())
    if shutil.disk_usage(dest).free<need+1024**3:raise OSError('Insufficient free space for the requested association files')
    with tempfile.NamedTemporaryFile('w') as listing:
        listing.write(''.join(r['relative_path']+'\n' for r in entries));listing.flush()
        cmd=['rsync','-av','--files-from='+listing.name]
        if a.control_path:cmd+=['-e','ssh -S '+str(a.control_path)]
        cmd += [a.host+':'+meta['remote_root']+'/',str(dest)+'/']
        subprocess.run(cmd,check=True)
    for r in entries:
        p=dest/r['relative_path']
        if p.stat().st_size!=int(r['bytes']) or checksum(p,'md5')!=r['md5']:raise ValueError('Downloaded association checksum differs')
    print('Verified full association files:',len(entries))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare-transfer','pack','fetch-full'])
    p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--transfer',type=Path);p.add_argument('--host',default='ntanduk@login.hpc.ncsu.edu')
    p.add_argument('--control-path',type=Path);p.add_argument('--kind',choices=['all','sums'],default='all')
    a=p.parse_args()
    if a.action=='pack' and a.transfer is None:p.error('--transfer required for pack')
    {'prepare-transfer':prepare,'pack':pack,'fetch-full':fetch}[a.action](a)
