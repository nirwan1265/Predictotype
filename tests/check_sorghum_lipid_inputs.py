"""Check pseudocount-aware class sums and bounded VCF audit on synthetic data."""
import csv
import importlib.util
import math
import tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def module(name):
    spec=importlib.util.spec_from_file_location(name,ROOT/'scripts'/f'{name}.py')
    result=importlib.util.module_from_spec(spec);spec.loader.exec_module(result)
    return result


prep=module('prepare_sorghum_lipid_sums')
audit=module('audit_sorghum_lipid_genotypes')
assert math.isclose(prep.class_sum({'a':math.log10(3),'b':math.log10(4)},['a','b']),math.log10(6))
with tempfile.TemporaryDirectory() as tmp:
    base=Path(tmp);source=base/'source';source.mkdir();mapping=[]
    for trial,columns in [('CTL',{'A':2.,'B':3.}),('LIN',{'A':5.,'C':7.})]:
        record=dict(LineRaw='PI1',**{c:math.log10(v+1) for c,v in columns.items()},Sum_PC=math.log10(sum(columns.values())+1))
        prep.write(source/f'{trial}_log10_species_and_class_sums.csv',[record])
        mapping.extend(dict(trial=trial,type='species',column=c,name=c,lipid_class='PC') for c in columns)
        mapping.append(dict(trial=trial,type='class_sum',column='Sum_PC',name='PC',lipid_class='PC'))
    prep.write(source/'prediction_name_map.csv',mapping)
    result=prep.prepare(source,base/'output')
    assert result['shared_class_species']==1 and result['outcomes']==2
    assert math.isclose(float(prep.read(base/'output/CTL_matched_class_sums.csv')[0]['Sum_PC']),math.log10(3))
    assert math.isclose(float(prep.read(base/'output/LIN_matched_class_sums.csv')[0]['Sum_PC']),math.log10(6))
    try:prep.prepare(source,base/'output')
    except FileExistsError:pass
    else:raise AssertionError('Existing private input directory was overwritten')
    vcf=base/'test.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n##reference=example\n'
                   '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPI1\n'
                   '1\t1\tx\tA\tG\t.\tPASS\t.\tGT\t0/1\n'
                   '1\t2\ty\tC\tT\t.\tPASS\t.\tGT\t1/1\n')
    report,ids,sites=audit.inspect(vcf,1)
    assert ids==['PI1'] and len(sites)==1 and report['prefix_counts']['prefix_records']==1
    assert audit.accession_key('PI-0001')=='PI1'
    assert audit.accession_key('PI1:library2')=='PI1:library2'
print('Sorghum class-sum reconstruction and bounded VCF checks passed. No models fitted.')
