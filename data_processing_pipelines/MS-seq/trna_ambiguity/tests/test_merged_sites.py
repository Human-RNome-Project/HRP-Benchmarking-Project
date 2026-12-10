"""Regression tests for cluster and site ambiguity.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import unittest

from merged_bedrmod import placements
from merged_sites import Coordinates, Residue, parse_residues, project_match, resolve_sites
from test_trna_groups import match
from trna_groups import spectrum_evidence


class MergedSiteTests(unittest.TestCase):
    def test_merged_placements_count_loci_and_skip_only_missing_residues(self):
        sequences = dict(a="ACG", b="ACG", c="ACG", other="ACG")
        coords = Coordinates({"g": "ACGACG"}, {"a": [1,None,3], "b": [1,None,3], "c": [4,5,6]}, {})
        hits = [{"member": name, "group": "g" if name != "other" else None, "start": 0, "end": 3}
                for name in sequences]
        observed = placements({"sequence": "AC[m2G]p", "mappings": hits}, sequences, coords)
        self.assertEqual(observed, {
            ("g", ((1, "A", "A"), (3, "m2G", "G"))),
            ("g", ((4, "A", "A"), (5, "C", "C"), (6, "m2G", "G"))),
        })

    def test_unassigned_placement_does_not_make_cluster_specific(self):
        a = match()
        a['mappings'].append({'member':'other','group':None,'start':0,'end':3})
        item = spectrum_evidence([a], .05)[0]
        self.assertEqual(item['groups'], ['groupA'])
        self.assertEqual(item['unassigned'], ['other'])
        self.assertEqual(item['status'], 'ambiguous_with_unassigned')

    def test_same_cluster_different_positions_and_offsets(self):
        a = [Residue(i,i,'A','') for i in [3,4,5]]
        b = [Residue(i,i,'A','') for i in [4,5,6]]
        cases = {s['merged_position']:s['site_status'] for s in resolve_sites([a,b])}
        self.assertEqual(cases,{3:'ambiguous_coordinate',4:'ambiguous_fragment_offset',
                                5:'ambiguous_fragment_offset',6:'ambiguous_coordinate'})

    def test_modification_presence_and_identity_are_distinct(self):
        a = [Residue(3,3,'A','m1A'),Residue(4,4,'U','')]
        b = [Residue(3,3,'A','m6A'),Residue(4,4,'U','Um')]
        cases = {s['merged_position']:s['site_status'] for s in resolve_sites([a,b])}
        self.assertEqual(cases,{3:'resolved_presence_ambiguous_label',4:'ambiguous_modification_presence'})

    def test_terminal_groups_single_character_modifications_and_excluded_coordinates(self):
        self.assertEqual(parse_residues('p[m6A]DQc','AUG'), ['m6A','D','Q'])
        coords = Coordinates({'group':'AACCG'}, {'member':[1,3,4]}, {'member':{2}})
        place = {'member':'member','start':1,'end':3}
        rows = project_match({'sequence':'CQp'},place,{'member':'ACG'},coords)
        self.assertEqual(rows,[Residue(3,3,'C',''),Residue(None,4,'G','Q')])
