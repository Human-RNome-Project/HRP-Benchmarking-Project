"""Regression tests for scientific counting and mapping invariants.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import json
from pathlib import Path
import tempfile
import unittest

from trna_groups import (load_reference, spectrum_evidence,
                         unique_object, validate_cutoff)


def match(mid=1, observation=1, group="groupA", member="rna1", score=20, q=0.01):
    return {"id": mid, "input_file_id": 1, "observation_id": observation,
            "score": score, "q_value": q, "sequence": "ACGp",
            "mappings": [{"group": group, "member": member, "start": 0, "end": 3}]}


class GroupEvidenceTests(unittest.TestCase):
    def test_same_group_multiple_members_not_multiple_spectra(self):
        row = match()
        row["mappings"] += [{"group": "groupA", "member": "rna2", "start": 2, "end": 5},
                            {"group": "groupA", "member": "rna1", "start": 10, "end": 13}]
        evidence = spectrum_evidence([row], 0.05)
        self.assertEqual(len(evidence), 1)
        self.assertEqual(evidence[0]["groups"], ["groupA"])
        self.assertEqual(evidence[0]["members"], ["rna1", "rna2"])
        self.assertEqual(evidence[0]["status"], "within_group_ambiguous")

    def test_equal_score_sequences_in_different_groups_remain_ambiguous(self):
        a = match()
        b = match(mid=2, group="groupB", member="rna2", q=None)
        b["sequence"] = "AGCp"
        for rows in ([a, b], [b, a]):
            result = spectrum_evidence(rows, 0.05)[0]
            self.assertEqual(result["groups"], ["groupA", "groupB"])
            self.assertTrue(result["accepted"])
            self.assertEqual(result["status"], "cross_group_ambiguous")
            self.assertEqual(b["q_value"], None)

    def test_lower_score_alternative_does_not_add_a_group(self):
        result = spectrum_evidence([match(), match(mid=2, group="groupB", score=19)], 0.05)[0]
        self.assertEqual(result["groups"], ["groupA"])

    def test_no_invented_q_values_or_rescue_by_lower_hit(self):
        result = spectrum_evidence([match(q=None), match(mid=2, score=19)], 0.05)[0]
        self.assertFalse(result["accepted"])
        self.assertIsNone(result["q_value"])

    def test_identical_gene_aliases_are_not_single_gene_evidence(self):
        result = spectrum_evidence([match(member="rna1=rna2")], 0.05)[0]
        self.assertEqual(result["status"], "within_group_ambiguous")

    def test_cutoff_zero_and_boundary_are_honored(self):
        self.assertTrue(spectrum_evidence([match(q=0)], 0)[0]["accepted"])
        self.assertFalse(spectrum_evidence([match(q=0.0001)], 0)[0]["accepted"])
        self.assertTrue(spectrum_evidence([match(q=0.05)], 0.05)[0]["accepted"])
        self.assertFalse(spectrum_evidence([match(q=0.05001)], 0.05)[0]["accepted"])

    def test_bad_cutoffs_are_rejected_not_clamped(self):
        for value in (-0.1, 1.1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                validate_cutoff(value)

    def test_spectrum_ids_from_different_inputs_remain_separate(self):
        a, b = match(), match(mid=2)
        b["input_file_id"] = 2
        self.assertEqual(len(spectrum_evidence([a, b], 0.05)), 2)


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.fasta = self.root / "input.fa"
        self.forward = self.root / "forward.json"
        self.reverse = self.root / "reverse.json"
        self.fasta.write_text(">rna1=rna2\nACG\n>rna3\nACGU\n")
        self.forward.write_text(json.dumps({"rna1=rna2": "chosen_group", "rna3": "chosen_group"}))
        self.reverse.write_text(json.dumps({"chosen_group": ["rna1=rna2", "rna3"]}))

    def tearDown(self):
        self.tmp.cleanup()

    def test_exact_group_names_and_different_lengths_are_preserved(self):
        seqs, mapping, groups, aliases = load_reference(self.fasta, self.forward, self.reverse)
        self.assertEqual(groups, {"chosen_group": ["rna1=rna2", "rna3"]})
        self.assertEqual(seqs["rna3"], "ACGU")
        self.assertEqual(aliases["rna2"], "rna1=rna2")

    def test_missing_member_is_rejected(self):
        self.forward.write_text(json.dumps({"rna3": "chosen_group"}))
        with self.assertRaisesRegex(ValueError, "match the FASTA"):
            load_reference(self.fasta, self.forward)

    def test_inconsistent_reverse_mapping_is_rejected(self):
        self.reverse.write_text(json.dumps({"chosen_group": ["rna3"]}))
        with self.assertRaisesRegex(ValueError, "disagrees"):
            load_reference(self.fasta, self.forward, self.reverse)

    def test_duplicate_keys_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "Duplicate JSON"):
            json.loads('{"a":"g1","a":"g2"}', object_pairs_hook=unique_object)

    def test_cluster_headers_and_dna_fasta_from_reference_provider(self):
        self.fasta.write_text(">rna1=rna2\nACG\n>rna3\nACGT\n")
        self.reverse.write_text(json.dumps({"chosen_group isoform note": ["rna1=rna2", "rna3"]}))
        sequences, mapping, _, _ = load_reference(self.fasta, None, self.reverse)
        self.assertEqual(sequences["rna3"], "ACGU")
        self.assertEqual(mapping, json.loads(self.forward.read_text()))
        self.assertIn("ACGT", self.fasta.read_text())

    def test_ambiguous_cluster_assignments_are_rejected(self):
        for other in ("chosen_group extra", "other_group"):
            self.reverse.write_text(json.dumps({"chosen_group": ["rna3"], other: ["rna3"]}))
            with self.assertRaisesRegex(ValueError, "duplicate"):
                load_reference(self.fasta, None, self.reverse)
