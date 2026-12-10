"""Check consumer coordinate conventions and preservation of ambiguity.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from collections import Counter
import csv
import json
import tempfile
from pathlib import Path
import unittest

from merged_sites import Residue, resolve_sites
from phase_exports import contiguous, phase2_rows, phase3_fragments, phase3_sites, read_evidence
from trna_groups import write_tsv


class PhaseExportTests(unittest.TestCase):
    def _read_placements(self, alignments):
        group = 'hs_tRNAGly_CCC'
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            spectra = [dict(observation_id='4431', accepted=1, psm_q=.04,
                            clusters_json=json.dumps([group]), unassigned_members_json='[]')]
            mappings = [dict(observation_id='4431', cluster=group, is_top=1,
                             reference_fragment=''.join(r.base for r in aligned),
                             usable_merged_positions_json=json.dumps([r.position for r in aligned]))
                        for aligned in alignments]
            sites = [dict(observation_id='4431', cluster=group, merged_position=site['merged_position'],
                          site_status=site['site_status'],
                          observed_base_and_labels_json=json.dumps(site['observed_states']))
                     for site in resolve_sites(alignments)]
            for name, rows in [('spectrum_evidence', spectra), ('individual_mappings', mappings),
                               ('site_observations', sites)]:
                write_tsv(path / (name + '.tsv'), list(rows[0]), rows)
            return read_evidence(path)

    def test_scan_4431_localization_ties_cover_the_entire_13mer(self):
        # Four tied localizations agree on the Gly-CCC backbone at 30..42.
        alignments = [[Residue(p, p, base, 'm'+base+'?' if p in (a, b) else '')
                       for p, base in enumerate('AUUCCCAUUCUUG', 30)]
                      for a in (32, 33) for b in (38, 39)]
        support, fragments = self._read_placements(alignments)
        self.assertEqual(support, {})
        self.assertEqual(fragments, {('hs_tRNAGly_CCC', 29, 41, 'A', 1): {'4431': .04}})

    def test_coverage_respects_reference_gaps_and_uncertain_coordinates(self):
        # The two placements share 5, 6 and 8. Only one covers 9 or 10.
        alignments = [[Residue(p, p, 'A', '') for p in (5, 6, 8, tail)] for tail in (9, 10)]
        _, fragments = self._read_placements(alignments)
        self.assertEqual(set(fragments), {('hs_tRNAGly_CCC', 4, 5, 'A', 1),
                                          ('hs_tRNAGly_CCC', 7, 7, 'A', 1)})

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
