"""Small synthetic legacy-header regression test; no imputation or models."""
import gzip
import importlib.util
import io
from pathlib import Path
import shutil
import subprocess
import tempfile

spec=importlib.util.spec_from_file_location('indexer',Path(__file__).resolve().parents[1]/'scripts/maize_genomewide_imputation.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
with tempfile.TemporaryDirectory() as folder:
    p=Path(folder);source=p/'legacy.vcf.gz'
    text=('##fileformat=VCFv4.0\n'
          '##SAMPLE=<ID=A,Description=Unquoted words,Duplicate=x,Duplicate=y>\n'
          '##FORMAT=<ID=PL,Number=.,Type=Float,Description="legacy">\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n'
          '1\t10\trs1\tG\tA\t.\tLegacyFilter\tUNDECLARED=5\tGT:PL\t0/1:1,2,3\t./.:.\n'
          '2\t20\trs2\tC\tT,G\t.\tPASS\t.\tDP:GT\t9:2|1\t5:0/0\n')
    with gzip.open(source,'wt') as f:f.write(text)
    out=io.BytesIO();report=m.stream_gt_subset(source,['B','A'],out)
    content=out.getvalue();assert report['nuclear_records']==2
    assert b'##SAMPLE' not in content and b'ID=PL' not in content
    rows=[r.split(b'\t') for r in content.splitlines() if not r.startswith(b'#')]
    assert rows[0][3:5]==[b'G',b'A'] and rows[0][9:]==[b'./.',b'0/1']
    assert rows[1][3:5]==[b'C',b'T,G'] and rows[1][9:]==[b'0/0',b'2|1']
    try:m.stream_gt_subset(source,['MISSING'],io.BytesIO())
    except ValueError:pass
    else:raise AssertionError('Missing sample accepted')
    bcftools=shutil.which('bcftools') or '/opt/homebrew/bin/bcftools'
    subprocess.run([bcftools,'view','-Ob','-o',str(p/'test.bcf'),'-'],input=content,check=True)
    subprocess.run([bcftools,'index',str(p/'test.bcf')],check=True)
    ids=subprocess.check_output([bcftools,'query','-l',str(p/'test.bcf')],text=True).splitlines()
    assert ids==['B','A']
    old=p/'failed.bcf';old.write_bytes(b'partial');m.archive_partial([old])
    backups=list(p.glob('failed.bcf.incomplete-*'))
    assert not old.exists() and len(backups)==1 and backups[0].read_bytes()==b'partial'
print('Legacy header, sample order, GT preservation, BCF indexing and partial-output preservation checks passed.')
