"""Check that the container interface respects explicit search parameters.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from container_pipeline import overrides, parser, search
from phase_exports import figure_cutoff, reference_data, staged_output


class ContainerInterfaceTests(unittest.TestCase):
    def parse(self, *extra):
        return parser().parse_args(["sample.mzML", "--output-dir", "results", *extra])

    def test_omitted_parameters_leave_profile_unchanged(self):
        self.assertEqual(overrides(self.parse()), [])

    def test_zero_is_preserved_not_replaced_by_default(self):
        args = self.parse("--threads", "0", "--precursor-tolerance", "0", "--product-tolerance", "0", "--q-cutoff", "0")
        self.assertEqual(args.q_cutoff, 0)
        self.assertEqual(overrides(args), ["-precursor:mass_tolerance", "0.0", "-precursor:mass_tolerance_unit", "ppm",
                         "-fragment:mass_tolerance", "0.0", "-fragment:mass_tolerance_unit", "ppm", "-threads", "0"])

    def test_q_cutoff_only_applies_to_optional_figure(self):
        self.assertIsNone(figure_cutoff(self.parse()))
        self.assertEqual(figure_cutoff(self.parse("--figure6c")), .05)
        self.assertEqual(figure_cutoff(self.parse("--figure6c", "--q-cutoff", "0")), 0)
        with self.assertRaisesRegex(ValueError, "requires --figure6c"):
            figure_cutoff(self.parse("--q-cutoff", ".05"))

    def test_custom_parameters_pass_through_with_declared_units(self):
        args = self.parse("--threads", "7", "--precursor-tolerance", "9.25", "--product-tolerance", "12.5")
        self.assertEqual(overrides(args), ["-precursor:mass_tolerance", "9.25", "-precursor:mass_tolerance_unit", "ppm",
                         "-fragment:mass_tolerance", "12.5", "-fragment:mass_tolerance_unit", "ppm", "-threads", "7"])

    def test_invalid_parameters_are_rejected(self):
        import contextlib
        import io
        for flag, value in [("--threads", "-1"), ("--threads", "1.5"), ("--precursor-tolerance", "nan"),
                            ("--product-tolerance", "inf"), ("--product-tolerance", "-1"), ("--q-cutoff", "2")]:
            with self.subTest(flag=flag, value=value), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                self.parse(flag, value)

    def test_no_merge_rejects_projection_options(self):
        for option in (["--figure6c"], ["--position-dict", "pos.json"], ["--group-to-members", "map.json"],
                       ["--member-to-group", "map.json"], ["--merged-reference", "clusters.fa"]):
            with self.assertRaisesRegex(ValueError, "--no-merge"):
                reference_data(self.parse("--no-merge", *option))

    def test_shared_output_does_not_overwrite_results(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "other.bedrmod").touch()
            with staged_output(out, ["sample"], False) as stage:
                (stage / "sample.bedrmod").write_text("result")
                (stage / "scratch").touch()
            with self.assertRaisesRegex(ValueError, "already exists"):
                with staged_output(out, ["sample"], False):
                    self.fail("Overwriting an existing result")
            self.assertEqual({p.name for p in out.iterdir()}, {"other.bedrmod", "sample.bedrmod"})
            self.assertEqual((out / "sample.bedrmod").read_text(), "result")

    def test_failed_search_cleans_scratch_and_keeps_other_samples(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            mzml = root / "example.mzML"
            mzml.touch()
            args = parser(enhanced=True).parse_args([str(mzml), "--profile", "008", "--output-dir", tmp])
            with patch("container_pipeline.executable", return_value="DecoyDatabase"), \
                    patch("neonase.ms2_types", return_value={"centroid": 1}), \
                    patch("subprocess.run", side_effect=[None, subprocess.CalledProcessError(1, "NASE")]) as run:
                with self.assertRaises(subprocess.CalledProcessError):
                    search(args)
                command = run.call_args.args[0]
                self.assertFalse(command[command.index("-db_out") + 1].parent.exists())
            self.assertEqual(list(root.iterdir()), [mzml])


if __name__ == "__main__":
    unittest.main()
