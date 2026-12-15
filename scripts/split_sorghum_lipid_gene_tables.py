"""Split the complete primary candidate lists into readable phenotype tables.

No filtering by annotation or model count, and no GWAS or new significance test.
"""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path


def records(path):
    with path.open() as f:return list(csv.DictReader(f))


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def cell(value):return str(value).replace('|','\\|').replace('\n',' ').replace('\r',' ')


def build(root):
    dest=root/'phenotypes'
    if dest.exists():raise FileExistsError('Preserve existing per-phenotype tables; use a new review directory')
    inputs={kind:root/(kind+'_candidate_genes.csv') for kind in ('sum','ratio')}
    completion=json.loads((root/'review_complete.json').read_text())
    for path in inputs.values():
        if digest(path)!=completion['outputs'][path.name]:raise ValueError('Original gene table changed')
    dest.mkdir();index=[];summary=[];counts={}
    intro=('All positional candidate genes from the original primary significance threshold are included. '
           'Gene-body overlap or distance ≤25 kb on sorghum NCBIv3; no functional validation is implied. '
           'Tables separate CTL-like and LIN-like predicted scores. Model agreement is not independent replication. '
           'Descriptions are copied from the GFF3, including hypothetical proteins. '
           'Zero p-values indicate numerical underflow.\n\n')
    for kind,plural in (('sum','sums'),('ratio','ratios')):
        folder=dest/plural;folder.mkdir();allrows=records(inputs[kind]);bytrait=defaultdict(list)
        for r in allrows:bytrait[r['outcome']].append(r)
        total=0;index.append('## Lipid class sums\n' if kind=='sum' else '## Selected biological ratios\n')
        index.append('| Phenotype | CTL gene rows | LIN gene rows | Full table | CSV |\n|---|---:|---:|---|---|\n')
        for outcome,these in sorted(bytrait.items()):
            name=outcome.replace('/','_');these=sorted(these,key=lambda r:(r['condition'],int(r['chromosome']),int(r['gene_start']),r['gene_id']))
            csvpath=folder/(name+'.csv');mdpath=folder/(name+'.md')
            with csvpath.open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(these[0]),lineterminator='\n');w.writeheader();w.writerows(these)
            text='# '+outcome+(' class sum' if kind=='sum' else ' ratio')+': full candidate-gene table\n\n'+intro
            text+='[All columns and associated markers as CSV]('+name+'.csv) · [All phenotypes](../README.md)\n\n'
            if kind=='ratio':
                text+=('The last column lists supporting models where both component predictions vary. '
                       'A dash means support here comes only from ratios with a constant component; '
                       'these rows are preserved, not promoted as additional ratio-specific evidence.\n\n')
            for condition in ('CTL','LIN'):
                rr=[r for r in these if r['condition']==condition]
                text+='## '+condition+' — '+str(len(rr))+' gene rows\n\n'
                columns=['Gene ID','Chr','Gene interval','GFF3 annotation','Supporting models','Minimum raw p','Nearest hit distance (bp)']
                if kind=='ratio':columns+=['Models with both components variable']
                text+='| '+' | '.join(columns)+' |\n|'+ '|'.join('---' for _ in columns)+'|\n'
                for r in rr:
                    values=[r['gene_id'],r['chromosome'],r['gene_start']+'–'+r['gene_end'],r['description'] or 'Unspecified',
                        r['models'].replace(';',', '),r['min_p_value'],r['min_distance_bp']]
                    if kind=='ratio':values+=[r['models_both_variable'].replace(';',', ') or '—']
                    text+='| '+' | '.join(map(cell,values))+' |\n'
            mdpath.write_text(text)
            n={c:sum(r['condition']==c for r in these) for c in ('CTL','LIN')}
            index.append(f"| {outcome} | {n['CTL']} | {n['LIN']} | [View]({plural}/{name}.md) | [Download]({plural}/{name}.csv) |\n")
            summary.append(dict(kind=kind,phenotype=outcome,CTL_gene_rows=n['CTL'],LIN_gene_rows=n['LIN'],
                markdown=str(mdpath.relative_to(root)),csv=str(csvpath.relative_to(root))))
            if records(csvpath)!=these:raise ValueError('Split table differs from its source')
            total+=len(these)
        index.append('\n');counts[kind]=total
        if total!=len(allrows):raise ValueError('Candidate rows were lost')
    (dest/'README.md').write_text('# Complete sorghum candidate-gene tables by phenotype\n\n'+intro+''.join(index))
    with (dest/'index.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]),lineterminator='\n');w.writeheader();w.writerows(summary)
    provenance=dict(source_tables={str(p.relative_to(root)):digest(p) for p in inputs.values()},
        script_sha256=digest(Path(__file__)),phenotypes=len(summary),rows=counts,
        retained_all_source_rows=True,significance_threshold_changed=False,
        outputs={str(p.relative_to(dest)):digest(p) for p in dest.rglob('*') if p.is_file()})
    (dest/'complete.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(dict(phenotypes=len(summary),gene_rows=counts,output=str(dest)),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]/'result/sorghum_lipid_gwas')
    build(p.parse_args().root)
