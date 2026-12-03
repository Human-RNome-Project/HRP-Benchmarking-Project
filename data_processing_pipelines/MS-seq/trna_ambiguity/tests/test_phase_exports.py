"""Check consumer coordinate conventions and preservation of ambiguity.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from collections import Counter
import csv
import tempfile
from pathlib import Path
import unittest

from phase_exports import contiguous, phase2_rows, phase3_fragments, phase3_sites


class PhaseExportTests(unittest.TestCase):
    def test_fragment_gaps_are_split_for_inclusive_figure_bounds(self):
        self.assertEqual(list(contiguous([3,5,6,9])),[(2,2),(4,5),(8,8)])
        self.assertEqual(list(contiguous([])),[])

    def test_phase2_uses_percent_and_higher_better_score_with_legacy_labels(self):
        counts = {('hs_tRNA', 7, 'A'): Counter({'': 2, 'mA?': 1, None: 1})}
        support = {('hs_tRNA', 7, 'A', 'mxA'): .02}
        labels = {'mod_to_symbol': {'mxA': 'mxA'}, 'mod_to_id': {'mxA': 'mxA'}}
        row, = phase2_rows(counts, support, labels)
        self.assertEqual(row[:6],('hs_tRNA',6,7,'mxA','0.98','+'))
        self.assertEqual(row[9:],(4,'25','mxA','mxA'))

    def test_figure_files_keep_lower_better_q_and_multimapping(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            spans = {('hs_tRNA',2,3,'A',2): {'s1': .01}, ('hs_tRNA',2,3,'A',1): {'s2': .02}}
            phase3_fragments(folder/'fragments.bed',spans,.05)
            calls = {('hs_tRNA',3,'A'):Counter({'m1A':1,'m6A':1,'':2})}
            support = {('hs_tRNA',3,'A','m1A'):.01, ('hs_tRNA',3,'A','m6A'):.02}
            phase3_sites(folder/'sites.bed',calls,support,.05)

            def rows(file):
                return list(csv.reader([line for line in (folder/file).read_text().splitlines()
                                        if not line.startswith('#')], delimiter='\t'))

            unique, ambiguous = rows('fragments.bed')
            self.assertEqual(len(unique),14)
            self.assertEqual(unique[11:],['1','2','3'])
            self.assertEqual(ambiguous[11:],['2','2','3'])
            self.assertEqual(ambiguous[4],'0.01')
            overlay, = rows('sites.bed')
            self.assertEqual(len(overlay),16)
            self.assertEqual(overlay[:6],['hs_tRNA','2','3','mxA','+','0.01'])
            self.assertEqual(overlay[9:11],['4','50'])
