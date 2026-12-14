"""Extract the public Gesteiro 2023 Table S1 by PDF column coordinates.

Requires pdfplumber. Empty phenotype cells stay empty. No model fitting.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import pdfplumber


def extract(path, output):
    result = []
    with pdfplumber.open(path) as pdf:
        assert len(pdf.pages) == 8
        for page_index, page in enumerate(pdf.pages[:6]):
            grouped = []
            for word in page.extract_words():
                if not grouped or abs(grouped[-1][0] - word['top']) > 1.5:
                    grouped.append((word['top'], []))
                grouped[-1][1].append(word)
            for top, words in grouped:
                if page_index == 0 and top < 115:
                    continue
                cells = [[], [], [], []]
                for word in words:
                    x = (word['x0'] + word['x1']) / 2
                    col = 0 if x < 270 else 1 if x < 365 else 2 if x < 465 else 3
                    cells[col].append(word['text'])
                cells = [''.join(c) for c in cells]
                if not any(cells[1:]):
                    continue
                assert cells[0] and len(words) <= 7, (page_index, cells)
                for value in cells[1:]:
                    if value:
                        assert float(value) > 0, cells
                result.append(dict(genotype=cells[0], SACC=cells[1], SY=cells[2], GY=cells[3],
                                   pdf_page=page_index+1))
    assert len(result) > 200 and len({r['genotype'] for r in result}) == len(result)
    # Visual spot checks span the table and explicitly protect missing cells.
    by_name = {r['genotype']: r for r in result}
    assert by_name['4550.INBRED']['GY'] == '25.6495778'
    assert by_name['A321']['GY'] == ''
    assert by_name['H41']['SACC'] == '' and by_name['H41']['GY'] == '21.6171827'
    assert by_name['N523']['GY'] == ''
    assert by_name['ZS01250']['SACC'] == '158.040701'
    output.mkdir(parents=True, exist_ok=True)
    with (output/'Gesteiro2023_TableS1.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(result)
    provenance = dict(source_url='https://doi.org/10.3390/agronomy13051352',
        download_url='https://mdpi-res.com/d_attachment/agronomy/agronomy-13-01352/article_deploy/agronomy-13-01352-s001.zip',
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(), rows=len(result),
        observed={t:sum(bool(r[t]) for r in result) for t in ['GY','SY','SACC']},
        extraction='PDF word coordinates grouped by row and four fixed column regions; empty cells retained',
        units=dict(GY='g per plant, adjusted to 14% grain moisture',SY='g dry stover per plant',
                   SACC='nmol glucose per mg material per hour'),
        inspection='All six phenotype-table pages rendered and checked. Five explicit cell checks passed.')
    (output/'yield_extraction.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(provenance,indent=2))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args();extract(args.pdf,args.output)
