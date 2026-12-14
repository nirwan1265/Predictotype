"""Write a final batch report including failures; no fits or new association scans."""
import csv
import json
from pathlib import Path


def read(path):
    if not path.exists():return []
    with path.open() as f:return list(csv.DictReader(f))


def write(path,rows,cols):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,lineterminator='\n');w.writeheader();w.writerows(rows)


def main():
    root=Path('trait_batch_v1')
    experiments=read(Path('trait_inputs/experiments.csv'))
    scan=[];metrics=[];status=[]
    for e in experiments:
        out=root/e['trait']/e['target']
        for r in read(out/'gwas/summary.csv'):scan.append(dict(trait=e['trait'],target=e['target'],**r))
        for r in read(out/'evaluation.csv'):metrics.append(dict(trait=e['trait'],target=e['target'],**r))
        done=read(out/'completion_status.csv')
        status.append(dict(trait=e['trait'],target=e['target'],requested_models=9,
            completed_workers=sum(r['complete']=='TRUE' for r in done),
            annotation_complete=(out/'gwas/v5/v5_mapping_provenance.json').exists(),
            batch_annotation_complete=(out/'gwas/v5_batch/v5_mapping_provenance.json').exists()))
    write(root/'completion_report.csv',status,list(status[0]))
    if scan:write(root/'association_summary.csv',scan,list(scan[0]))
    if metrics:write(root/'evaluation_summary.csv',metrics,list(metrics[0]))
    summary=dict(experiments=len(status),requested_models=9*len(status),
        completed_workers=sum(r['completed_workers'] for r in status),
        annotated_experiments=sum(r['annotation_complete'] for r in status),
        fully_annotated_experiments=sum(r['batch_annotation_complete'] for r in status),
        interpretation='No target accuracy for unmeasured traits. NAM measured PH/EH/DTS/ASI scored only after prediction.',
        multiplicity='Primary per trait/population plus stricter Bonferroni across all requested traits/models/populations.')
    (root/'completion_report.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
