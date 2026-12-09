"""Exercise the public projection command using a small synthetic OMS.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from contextlib import closing
import csv
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest

from container_pipeline import PROFILES, validate_search_profile
from merged_sites import load_coordinates
from phase_exports import REFERENCE
from trna_groups import load_reference, read_matches


class OMSProjectionTests(unittest.TestCase):
    def test_bundled_reference_and_profiles(self):
        members, groups, _, _ = load_reference(
            REFERENCE / "reference.fasta", REFERENCE / "member_to_group.json",
            REFERENCE / "group_to_members.json", allow_unassigned=True)
        coordinate_map = load_coordinates(
            REFERENCE / "merged_reference.fasta", REFERENCE / "position_dict.json",
            members, groups, verify_terminal_cca=True)
        self.assertEqual(len(members), 260)
        self.assertEqual(len(members.keys() - groups.keys()), 9)
        self.assertEqual(len(coordinate_map.merged), 47)
        self.assertEqual(sum(map(len, coordinate_map.uncertain.values())), 3)
        for profile in (PROFILES / "classic").glob("*.ini"):
            if profile.name != "decoy_database.ini":
                with self.subTest(profile=profile.name):
                    validate_search_profile(profile)

    def test_rejects_profile_that_would_remove_ties(self):
        with tempfile.TemporaryDirectory() as work:
            profile = Path(work) / "unsafe.ini"
            profile.write_text("""<PARAMETERS><NODE name="NucleicAcidSearchEngine"><NODE name="1">
                <NODE name="fdr"><ITEM name="cutoff" value="0.05"/></NODE>
                </NODE></NODE></PARAMETERS>""")
            with self.assertRaisesRegex(ValueError, "requires fdr:cutoff=1"):
                validate_search_profile(profile)

    def test_projection_preserves_ambiguity_and_counts_spectra(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            members = root / "members.fasta"
            members.write_text(">A\nACG\n>B\nACG\n>unassigned\nACG\n")
            groups = root / "groups.json"
            groups.write_text(json.dumps({"A": "hs_tRNAExample", "B": "hs_tRNAExample"}))
            merged = root / "merged.fasta"
            merged.write_text(">hs_tRNAExample\nACG\n")
            positions = root / "positions.json"
            positions.write_text(json.dumps({member: dict(enumerate((1, 2, 3), 1)) for member in ("A", "B")}))
            oms = root / "search.oms"
            with closing(sqlite3.connect(oms)) as connection, connection:
                connection.executescript("""
                    CREATE TABLE CVTerm (id, name);
                    INSERT INTO CVTerm VALUES (1, 'MVH score'), (2, 'PSM-level q-value');
                    CREATE TABLE ID_ScoreType (id, cv_term_id, higher_better);
                    INSERT INTO ID_ScoreType VALUES (1, 1, 1), (2, 2, 0);
                    CREATE TABLE ID_ParentSequence (id, accession, sequence, is_decoy);
                    INSERT INTO ID_ParentSequence VALUES
                        (1, 'A', 'ACG', 0), (2, 'B', 'ACG', 0), (3, 'unassigned', 'ACG', 0);
                    CREATE TABLE ID_IdentifiedMolecule (id, identifier);
                    INSERT INTO ID_IdentifiedMolecule VALUES (1, '[m6A]CG'), (2, '[m1A]CG'), (3, 'ACG');
                    CREATE TABLE ID_ParentMatch (parent_id, molecule_id, start_pos, end_pos);
                    INSERT INTO ID_ParentMatch VALUES (1,1,0,2), (2,1,0,2), (3,2,0,2), (1,3,0,2);
                    CREATE TABLE ID_Observation (id, data_id, input_file_id, rt, mz);
                    INSERT INTO ID_Observation VALUES (1,'first',1,1,500), (2,'second',1,2,500), (3,'third',1,3,500);
                    CREATE TABLE ID_ObservationMatch (id, identified_molecule_id, observation_id, charge, adduct_id);
                    INSERT INTO ID_ObservationMatch VALUES
                        (1,1,1,-2,NULL), (2,1,2,-2,NULL), (3,2,2,-2,NULL), (4,3,3,-2,NULL);
                    CREATE TABLE ID_ObservationMatch_AppliedProcessingStep
                        (parent_id, processing_step_order, score_type_id, score);
                    INSERT INTO ID_ObservationMatch_AppliedProcessingStep VALUES
                        (1,1,1,20), (1,2,2,0.01), (2,1,1,20), (2,2,2,0.01),
                        (3,1,1,20), (4,1,1,20), (4,2,2,0.01);
                """)

            cli = REFERENCE.parent / "phase_exports.py"
            out = root / "results"
            command = [sys.executable, str(cli), "--input", f"example={oms}",
                       "--reference-fasta", str(members), "--member-to-group", str(groups),
                       "--merged-reference", str(merged), "--position-dict", str(positions)]
            default = subprocess.run([*command, "--output-dir", str(out)],
                                     check=True, capture_output=True, text=True)
            self.assertNotIn("Figure 6C", default.stdout)
            self.assertFalse((out / "phase3").exists())
            with (out / "merged_site_frequencies_pooled.tsv").open() as stream:
                site = next(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual(site["eligible_observations"], "2")
            self.assertEqual(site["modified_observations"], "1")
            self.assertEqual(site["modified_fraction"], "0.5")
            with (out / "samples/example/spectrum_evidence.tsv").open() as stream:
                spectra = {row["spectrum"]: row for row in csv.DictReader(stream, delimiter="\t")}
            self.assertEqual(spectra["first"]["cluster_status"], "within_group_ambiguous")
            self.assertEqual(spectra["first"]["site_status"], "resolved")
            self.assertEqual(spectra["second"]["cluster_status"], "ambiguous_with_unassigned")
            self.assertEqual(spectra["second"]["site_status"], "cluster_unresolved")
            self.assertTrue((out / "phase2/MS_tRNA.bed").is_file())
            figure = root / "figure"
            optional = subprocess.run([*command, "--figure6c", "--output-dir", str(figure)],
                                      check=True, capture_output=True, text=True)
            self.assertIn("Figure 6C", optional.stdout)
            standard_manifest = json.loads((out / "projection_manifest.json").read_text())
            figure_manifest = json.loads((figure / "projection_manifest.json").read_text())
            self.assertFalse(standard_manifest["figure6c"])
            self.assertTrue(figure_manifest["figure6c"])
            self.assertEqual(standard_manifest["summary"], figure_manifest["summary"])
            standard_files = standard_manifest["output_sha256"]
            figure_files = figure_manifest["output_sha256"]
            self.assertEqual(set(figure_files) - set(standard_files), {
                "phase3/example.bed", "phase3/tRNA_with_multimap.bed",
                "phase3/figure6c_omitted_mixed_base_sites.tsv"})
            for name, digest in standard_files.items():
                self.assertEqual(digest, figure_files[name], name)

            # Percolator q-values apply to winners; native route scores decide
            # within-spectrum ties. Annotated background parents are ineligible.
            with closing(sqlite3.connect(oms)) as connection, connection:
                connection.executescript("""
                    UPDATE CVTerm SET name='RNA route score' WHERE id=1;
                    INSERT INTO CVTerm VALUES (3,'percolator:score');
                    INSERT INTO ID_ScoreType VALUES (3,3,1);
                    INSERT INTO ID_ParentSequence VALUES (4,'BG_reference','ACG',0);
                    INSERT INTO ID_ParentMatch VALUES (4,1,0,2);
                    CREATE TABLE ID_ParentSequence_MetaInfo (parent_id,name,data_type_id,value);
                    INSERT INTO ID_ParentSequence_MetaInfo VALUES (4,'NASE:background',1,'true');
                """)
            seq, mapping, _, _ = load_reference(members, groups, allow_unassigned=True)
            records, score, higher = read_matches(oms, seq, mapping, allow_unassigned=True)
            self.assertEqual(score, "RNA route score")
            self.assertTrue(higher)
            self.assertEqual(len(records), 4)
            self.assertEqual({m["member"] for r in records for m in r["mappings"]}, set(seq))
            with closing(sqlite3.connect(oms)) as connection, connection:
                connection.execute("DELETE FROM ID_ParentSequence_MetaInfo")
            with self.assertRaisesRegex(ValueError, "BG_reference"):
                read_matches(oms, seq, mapping, allow_unassigned=True)
