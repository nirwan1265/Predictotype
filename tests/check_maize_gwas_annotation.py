"""Synthetic positional checks only: no real genotypes, model fitting or GWAS."""
import importlib.util
from pathlib import Path
import tempfile

spec = importlib.util.spec_from_file_location('annotation', Path(__file__).resolve().parents[1] / 'scripts/annotate_maize_regional_gwas.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
with tempfile.TemporaryDirectory() as temp:
    gff = Path(temp) / 'toy.gff3'
    gff.write_text('##gff-version 3\n#!genome-build AGPv4\n'
                   'Chr1\ttest\tgene\t30000\t31000\t.\t+\t.\tID=gene:TEST;description=Toy%20gene\n')
    genes, _ = m.genes(gff)
    assert m.chromosome('Chr1') == '1'
    assert m.chromosome('B73V4_ctg1') == 'B73V4_ctg1'
    assert m.nearby(genes['1'], 5000, 25000)[0]['distance_bp'] == 25000
    assert m.nearby(genes['1'], 4999, 25000) == []
    assert m.nearby(genes['1'], 56000, 25000)[0]['distance_bp'] == 25000
    assert m.nearby(genes['1'], 56001, 25000) == []
    for pos in [30000, 30500, 31000]:
        assert m.nearby(genes['1'], pos, 25000)[0]['relation'] == 'overlap'
    assert genes['1'][0]['description'] == 'Toy gene'
print('Synthetic annotation checks passed. No GWAS or prediction models were run.')
