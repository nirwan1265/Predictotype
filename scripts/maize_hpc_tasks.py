"""Slurm-safe, relocation-aware maize chunk runner. No work runs on import."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from datetime import datetime
from maize_genomewide_imputation import LENGTHS, chunks, require_free_space


def rows():
    return [dict(chromosome=c, core_start=s, core_end=e, start=l, end=r,
                 directory=f'chr{c}_{s}_{e}')
            for c, length in enumerate(LENGTHS, 1) for s, e, l, r in chunks(length)]


def expanded(row, window_mb=10):
    # Extend genomic context, retaining the 1 Mb validation margin and original output core.
    length = LENGTHS[int(row['chromosome'])-1]
    width = window_mb * 1000000
    flank = (width - 5000000) // 2
    left = max(1, min(row['core_start']-flank, length-width+1))
    return dict(row, start=left, end=left+width-1)


def complete(folder, row):
    marker = folder/'genomewide_chunk_complete.json'
    if not marker.exists():
        return False
    command = json.loads(marker.read_text())['command']
    for width in (10, 20):
        candidate = expanded(row, width)
        if all(flag in command and command[command.index(flag)+1] == str(candidate[flag[2:]])
               for flag in ('--start', '--end')):
            row.update(candidate)
            break
    for key in ('chromosome', 'start', 'end'):
        flag = '--'+key
        if flag not in command or command[command.index(flag)+1] != str(row[key]):
            raise ValueError(f'Completion parameters differ: {folder}: {key}')
    if '--allow-target-reference' not in command:
        raise ValueError('Unexpected imputation design')
    for name in ('core.imputed.vcf.gz', 'core.imputed.vcf.gz.csi', 'settings.json'):
        p = folder/name
        if not p.is_file() or not p.stat().st_size:
            raise ValueError(f'Incomplete completion marker: {p}')
    cfg = json.loads((folder/'settings.json').read_text())
    expected = dict(mode='ames', seed=123, maf=0.01, max_missing=0.05,
                    min_anchor_call_rate=0.1, mask_fraction=0.1, ne=100000,
                    cm_per_mb=1.0, target_reference_used=True)
    expected.update({k: row[k] for k in ('chromosome', 'start', 'end')})
    for key, value in expected.items():
        if key == 'chromosome' and str(cfg.get(key)) == str(value):
            continue
        if cfg.get(key) != value:
            raise ValueError(f'Completed settings differ: {folder}: {key}')
    return True


def atomic_json(path, value):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(value, indent=2)+'\n')
    tmp.replace(path)


def task(a):
    row = rows()[a.task_id-1]
    output = a.data/'maize-genomewide-imputation'
    folder = output/'chunks'/row['directory']
    statuses = output/'hpc_status'
    locks = output/'hpc_locks'
    statuses.mkdir(parents=True, exist_ok=True)
    locks.mkdir(parents=True, exist_ok=True)
    lock = locks/row['directory']
    lock.mkdir()  # Atomic exclusive lock; stale locks require explicit inspection.
    report = dict(row, task_id=a.task_id, status='failed')
    try:
        if complete(folder, row):
            subprocess.run(['bcftools', 'index', '-n', str(folder/'core.imputed.vcf.gz')], check=True)
            report.update(status='ok', reused=True)
            return
        if a.expand_context or a.window_mb:
            row = expanded(row, a.window_mb or 10)
            report.update(row)
        indexed = output/'indexed'
        for label in ('ames', f'goodman_chr{row["chromosome"]}'):
            for suffix in ('.bcf', '.bcf.csi', '.complete.json'):
                p = indexed/(label+suffix)
                if not p.is_file() or not p.stat().st_size:
                    raise FileNotFoundError(p)
        require_free_space(output, a.min_free_gb)
        if folder.exists():
            if not a.retry_partial:
                raise ValueError('Partial chunk exists; inspect then use --retry-partial')
            archive = output/'partial_archive'
            archive.mkdir(exist_ok=True)
            folder.rename(archive/(folder.name+'.'+datetime.now().strftime('%Y%m%d-%H%M%S')+f'.{os.getpid()}'))
        code = Path(__file__).resolve().parent/'maize_imputation.py'
        cmd = [sys.executable, str(code), 'ames', '--allow-target-reference',
               '--data-dir', str(a.data), '--concordance', str(a.concordance),
               '--chromosome', str(row['chromosome']), '--start', str(row['start']),
               '--end', str(row['end']), '--output', str(folder), '--jar', str(a.jar),
               '--java', a.java, '--threads', str(a.threads), '--memory-gb', str(a.memory_gb)]
        subprocess.run(cmd, check=True, env=dict(os.environ, MAIZE_INDEXED_DIR=str(indexed)))
        core = folder/'core.imputed.vcf.gz'
        subprocess.run(['bcftools', 'view', '-t', f'{row["chromosome"]}:{row["core_start"]}-{row["core_end"]}',
                        '-Oz', '-o', str(core), str(folder/'ames.imputed.vcf.gz')], check=True)
        subprocess.run(['bcftools', 'index', str(core)], check=True)
        atomic_json(folder/'genomewide_chunk_complete.json', dict(command=cmd))
        report.update(status='ok', reused=False)
    except BaseException as error:
        report['error'] = str(error)
        raise
    finally:
        atomic_json(statuses/(row['directory']+'.json'), report)
        lock.rmdir()
        print(json.dumps(report), flush=True)


def collect(a):
    output = a.data/'maize-genomewide-imputation'
    reports = []
    for row in rows():
        folder = output/'chunks'/row['directory']
        record = dict(row, status='missing', error='')
        try:
            if complete(folder, row):
                record.update(row)
                record['status'] = 'ok'
            else:
                status = output/'hpc_status'/(row['directory']+'.json')
                if status.exists():
                    old = json.loads(status.read_text())
                    record.update(status=old['status'], error=old.get('error', ''))
                elif folder.exists():
                    record['status'] = 'partial'
        except Exception as error:
            record.update(status='invalid', error=str(error))
        reports.append(record)
    dest = output/'hpc_chunk_status.csv'
    with dest.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(reports[0]))
        writer.writeheader(); writer.writerows(reports)
    counts = {s: sum(r['status']==s for r in reports) for s in sorted({r['status'] for r in reports})}
    print(json.dumps(dict(total=len(reports), counts=counts, report=str(dest)), indent=2))
    if counts.get('ok', 0)==len(reports):
        (output/'hpc_core_vcfs.txt').write_text(''.join(str(output/'chunks'/r['directory']/'core.imputed.vcf.gz')+'\n' for r in reports))
    else:
        # Never leave a stale complete-file list after detecting missing chunks.
        stale = output/'hpc_core_vcfs.txt'
        if stale.exists(): stale.rename(output/'hpc_core_vcfs.previous.txt')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=['task', 'collect'])
    root = Path('/share/maize/ntanduk/imputation')
    p.add_argument('--data', type=Path, default=root/'Ames_Goodman')
    p.add_argument('--concordance', type=Path)
    p.add_argument('--jar', type=Path, default=root/'software/beagle.27Feb25.75f.jar')
    p.add_argument('--java', default='java')
    p.add_argument('--task-id', type=int)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--memory-gb', type=int, default=8)
    p.add_argument('--min-free-gb', type=float, default=50)
    p.add_argument('--retry-partial', action='store_true')
    p.add_argument('--expand-context', action='store_true', help='Use 10 Mb input windows for missing cores only')
    p.add_argument('--window-mb', type=int, choices=(10, 20), help='Input window for missing cores only')
    a = p.parse_args()
    if a.concordance is None: a.concordance = a.data/'concordance-20261211-094936'
    if a.action=='task':
        if a.task_id is None or not 1<=a.task_id<=len(rows()): p.error(f'--task-id must be 1..{len(rows())}')
        task(a)
    else: collect(a)

if __name__=='__main__': main()
