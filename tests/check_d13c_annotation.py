"""Tiny positional-annotation checks; no GWAS or model fitting."""
import sys
from pathlib import Path
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from annotate_d13c_gwas import parse_gff, annotate_site


class AnnotationChecks(unittest.TestCase):
    def test_inclusive_overlap_parents_ties_strand_and_bounds(self):
        with tempfile.TemporaryDirectory() as tmp:
            gff=Path(tmp)/'test.gff3'
            gff.write_text('''##gff-version 3
##sequence-region 1 1 1000
#!genome-version TAIR10
1\ta\tgene\t100\t200\t.\t+\t.\tID=gene:A;gene_id=A;Name=A%3B1;description=alpha%3Bbeta
1\ta\tmRNA\t100\t200\t.\t+\t.\tID=transcript:A.1;Parent=gene:A
1\ta\texon\t100\t120\t.\t+\t.\tParent=transcript:A.1
1\ta\tCDS\t110\t120\t.\t+\t0\tParent=transcript:A.1
1\ta\tncRNA_gene\t200\t250\t.\t-\t.\tID=gene:B;gene_id=B;Name=B
1\ta\tlnc_RNA\t200\t250\t.\t-\t.\tID=transcript:B.1;Parent=gene:B
1\ta\texon\t200\t250\t.\t-\t.\tParent=transcript:B.1
1\ta\tgene\t400\t450\t.\t+\t.\tID=gene:C;gene_id=C;Name=C
''')
            sites={('1',p) for p in [99,100,110,150,200,325]}
            genes,contexts,header=parse_gff(gff,sites)
            def ann(p,w=10):return annotate_site('1',p,genes,contexts,w)
            at_start=ann(100)[0]
            self.assertEqual(at_start['gene_relation'],'overlap')
            self.assertEqual(at_start['gene_name'],'A;1')
            self.assertEqual(at_start['description'],'alpha;beta')
            self.assertEqual(ann(99)[0]['distance_to_gene_bp'],1)
            self.assertEqual(ann(99)[0]['position_relative_to_gene'],'upstream')
            self.assertEqual(ann(110)[0]['overlapping_features'],'CDS;exon')
            self.assertEqual(ann(150)[0]['overlapping_features'],'gene_body_no_exon_overlap')
            self.assertEqual({r['gene_id'] for r in ann(200) if r['gene_relation']=='overlap'},{'A','B'})
            ties=ann(325)
            self.assertEqual({r['gene_id'] for r in ties},{'B','C'})
            self.assertTrue(all(r['distance_to_gene_bp']==75 and r['is_nearest'] for r in ties))
            self.assertTrue(all(r['position_relative_to_gene']=='upstream' for r in ties))
            self.assertTrue(all(r['gene_relation']=='nearest_outside_window' for r in ties))
            with self.assertRaisesRegex(ValueError,'outside declared GFF'):
                parse_gff(gff,{('1',1001)})


if __name__=='__main__':unittest.main()
