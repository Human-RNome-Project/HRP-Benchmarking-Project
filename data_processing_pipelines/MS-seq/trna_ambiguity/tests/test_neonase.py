"""Regression cases for acquisition handling in the NeoNASE workflow.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from container_pipeline import PROFILES, overrides, parser, select_neonase_inputs, validate_search_profile
from nase_runtime import check_decoy_ini, check_nase_ini
from neonase import ACQUISITIONS, ms2_types, preparation, PROFILE


class AcquisitionTests(unittest.TestCase):
    def test_only_ms2_spectrum_params_count(self):
        with TemporaryDirectory() as work:
            path = Path(work) / "example.mzML"
            path.write_text("""<indexedmzML xmlns="urn:mzml"><mzML>
                <referenceableParamGroupList><referenceableParamGroup id="p">
                <cvParam accession="MS:1000511" value="2"/><cvParam accession="MS:1000128"/>
                </referenceableParamGroup></referenceableParamGroupList><run><spectrumList>
                <spectrum><cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000127"/></spectrum>
                <spectrum><referenceableParamGroupRef ref="p"/><scanList><scan>
                <cvParam accession="MS:1000127"/></scan></scanList></spectrum>
                </spectrumList></run></mzML></indexedmzML>""")
            self.assertEqual(ms2_types(path), {"profile": 1})
            self.assertEqual(preparation(ms2_types(path), "auto"), "profile")
            self.assertEqual(preparation({"centroid": 7}, "auto"), "centroid")

    def test_mixed_and_unknown_annotations(self):
        with self.assertRaisesRegex(ValueError, "Mixed"):
            preparation({"centroid": 3, "profile": 1}, "auto")
        with self.assertRaisesRegex(ValueError, "Missing"):
            preparation({"unknown": 2, "centroid": 3}, "auto")
        self.assertEqual(preparation({"unknown": 3}, "centroid"), "centroid")
        with self.assertRaisesRegex(ValueError, "conflicts"):
            preparation({"centroid": 1}, "profile")

    def test_native_profile_requires_target_decoy_fdr(self):
        validate_search_profile(PROFILE, enhanced=True)
        with TemporaryDirectory() as work:
            path = Path(work) / "no-decoys.ini"
            path.write_text("""<PARAMETERS><NODE name="NucleicAcidSearchEngine"><NODE name="1">
                <NODE name="fdr"><ITEM name="cutoff" value="1"/></NODE>
                </NODE></NODE></PARAMETERS>""")
            for enhanced in (True, False):
                with self.assertRaisesRegex(ValueError, "target-decoy"):
                    validate_search_profile(path, enhanced=enhanced)

    def test_all_classic_profiles_and_tool_selection(self):
        check_decoy_ini(PROFILES / "decoy_database.ini")
        for folder, default in (("NASE_rRNA", "HRP_C_001_1.ini"), ("NASE_tRNA/classic", "HRP_C_001_3.ini")):
            directory = PROFILES.parent / folder
            self.assertEqual((directory / "NASE.ini").read_bytes(), (directory / default).read_bytes())
            for path in directory.glob("*.ini"):
                with self.subTest(path=path):
                    if path.name == "decoy_database.ini":
                        check_decoy_ini(path)
                        with self.assertRaisesRegex(ValueError, "NucleicAcidSearchEngine:1"):
                            check_nase_ini(path)
                    else:
                        check_nase_ini(path)
                        with self.assertRaisesRegex(ValueError, "DecoyDatabase:1"):
                            check_decoy_ini(path)
                        with self.assertRaisesRegex(ValueError, "classic NASE"):
                            check_nase_ini(path, enhanced=True)
        with self.assertRaisesRegex(ValueError, "NeoNASE"):
            check_nase_ini(PROFILE)

    def test_figure_tracks_are_opt_in_and_do_not_change_search_arguments(self):
        opts = ["sample.mzML", "--output-dir", "result"]
        for enhanced in (True, False):
            cli = parser(enhanced=enhanced)
            standard = vars(cli.parse_args(opts))
            figure = vars(cli.parse_args(opts + ["--figure6c"]))
            self.assertFalse(standard.pop("figure6c"))
            self.assertTrue(figure.pop("figure6c"))
            self.assertEqual(standard, figure)

    def test_default_and_acquisition_settings(self):
        opts = ["sample.mzML", "--output-dir", "result"]
        cli = parser(enhanced=True)
        for incomplete in ([], ["--precursor-tolerance", "10"], ["--product-tolerance", "10"]):
            with self.assertRaisesRegex(ValueError, "precursor-tolerance"):
                select_neonase_inputs(cli.parse_args(opts + incomplete))
        args = cli.parse_args(opts + ["--precursor-tolerance", "0", "--product-tolerance", "7.5"])
        select_neonase_inputs(args)
        self.assertEqual((args.profile, args.nase_ini), (None, PROFILE))
        self.assertIsNone(check_nase_ini(PROFILE, enhanced=True).find(".//ITEM[@name='mass_tolerance']"))
        for name, precursor, product in [("001", 10, 10), ("008", 10, 15), ("015", 20, 20)]:
            args = cli.parse_args(opts + ["--profile", name])
            select_neonase_inputs(args)
            self.assertEqual(args.nase_ini, ACQUISITIONS[name])
            validate_search_profile(args.nase_ini, enhanced=True)
            settings = check_nase_ini(args.nase_ini, enhanced=True)
            def value(section, key):
                return settings.find(f"NODE[@name='{section}']/ITEM[@name='{key}']").get("value")
            self.assertEqual(float(value("precursor", "mass_tolerance")), precursor)
            self.assertEqual(float(value("fragment", "mass_tolerance")), product)
            isotopes = settings.findall("NODE[@name='precursor']/ITEMLIST[@name='isotopes']/LISTITEM")
            self.assertEqual([int(el.get("value")) for el in isotopes], [0,1,2,3] + ([-1] if name=="008" else []))
            self.assertEqual(value("scoring", "method"), "route")
            self.assertEqual(value("candidates", "method"), "graph")
            self.assertEqual(value("rescoring", "enable"), "true")
            self.assertEqual(value("background", "enable"), "true")
            self.assertEqual(float(value("report", "require_coverage")), 0)

    def test_custom_neo_settings_and_fasta(self):
        args = parser(enhanced=True).parse_args(["input.mzML", "reference.fa", "--output-dir", "out",
            "--nase-ini", "custom.ini", "--precursor-tolerance", "0", "--threads", "0"])
        select_neonase_inputs(args)
        self.assertIsNone(args.profile)
        self.assertEqual(args.nase_ini, Path("custom.ini"))
        self.assertEqual(args.reference_fasta, Path("reference.fa"))
        self.assertEqual(overrides(args), ["-precursor:mass_tolerance", "0.0",
                        "-precursor:mass_tolerance_unit", "ppm", "-threads", "0"])

    def test_reject_protein_decoys_and_empty_settings(self):
        with TemporaryDirectory() as work:
            path = Path(work) / "decoy.ini"
            for item in ('<ITEM name="type" value="protein"/>', '<ITEM name="threads" value="1"/>', ''):
                path.write_text(f'<PARAMETERS><NODE name="DecoyDatabase"><NODE name="1">{item}</NODE></NODE></PARAMETERS>')
                with self.assertRaisesRegex(ValueError, "DecoyDatabase"):
                    check_decoy_ini(path)

    def test_explicit_extra_output_is_rejected_before_search(self):
        with TemporaryDirectory() as work:
            path = Path(work) / "extra.ini"
            path.write_text(PROFILE.read_text().replace(
                '<NODE name="rescoring"', '<ITEM name="log" value="debug.log" type="string"/><NODE name="rescoring"'))
            with self.assertRaisesRegex(ValueError, "output path for log"):
                validate_search_profile(path, enhanced=True)
