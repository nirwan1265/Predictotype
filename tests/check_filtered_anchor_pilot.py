"""Synthetic anchor-filter checks; no actual imputation."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import arabidopsis_filtered_anchor_pilot as m


class FilterChecks(unittest.TestCase):
    def test_selection_and_fixed_truth(self):
        rows=[dict(status=status,paired_calls='135',matches=str(matches),chromosome='1',position=str(pos),
            reference_marker=f'v{pos}',reference_A1='A',reference_A2='C')
            for status,matches,pos in [('direct_candidate',134,1),('direct_candidate',133,2),
                ('strand_ambiguous',135,3),('direct_candidate',135,4)]]
        anchors=m.choose_anchors(rows)
        self.assertEqual(set(anchors),{('1',1,'v1'),('1',4,'v4')})
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'input.vcf';dest=root/'filtered.vcf'
            source.write_text('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n'+
                ''.join(f'1\t{i}\tv{i}\tC\tA\t.\tPASS\t.\tGT\t0/0\n' for i in range(1,5)))
            self.assertEqual(m.filter_target(source,dest,anchors,{('1',5,'C','A')}),(4,2))
            self.assertEqual([x.split('\t')[2] for x in dest.read_text().splitlines()[1:]],['v1','v4'])
            with self.assertRaisesRegex(ValueError,'Hidden scoring'):
                m.filter_target(source,dest,anchors,{('1',4,'C','A')})
            anchors[('1',1,'v1')]['reference_A1']='G'
            with self.assertRaisesRegex(ValueError,'alleles disagree'):
                m.filter_target(source,dest,anchors,set())


if __name__=='__main__':unittest.main()
