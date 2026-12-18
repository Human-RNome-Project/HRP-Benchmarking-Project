"""Regression test for the consensus CLI mapping switches.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class MappingOptionsTest(unittest.TestCase):
    def test_mapping_before_consensus_filters(self):
        script = Path(__file__).resolve().parents[1] / "consensus_creation_main.py"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            samples = root / "input"
            samples.mkdir()
            (samples / "run.bedrmod").write_text(
                "hs_tRNAAla_AGC\t8\t9\t99990\t0.01\t+\t8\t9\t0,0,0\t50\t100\t1\t5\t10\n"
                "hs_tRNAAla_AGC\t9\t10\t99990\t0.01\t+\t9\t10\t0,0,0\t50\t100\t2\t6\t11\n"
            )
            for flag, expected in [(None, ["1"]), ("--unique-mapping", ["1"]),
                                   ("--no-unique-mapping", ["1", "2"])]:
                with self.subTest(flag=flag):
                    out = root / (flag or "default")
                    out.mkdir()
                    cmd = [sys.executable, str(script), "--input-folder", str(samples),
                           "--out-file", str(out / "consensus.bed"), "--tRNA"]
                    if flag:
                        cmd.append(flag)
                    subprocess.run(cmd, check=True, stdout=subprocess.PIPE)
                    # Check the per-sample file before the independent site filters.
                    lines = (out / "run_merged_fragments.bedrmod").read_text().splitlines()
                    self.assertCountEqual([row.split("\t")[11] for row in lines
                                           if not row.startswith("#")], expected)
                    final = (out / "consensus.bed").read_text().splitlines()
                    self.assertEqual(sum(not row.startswith("#") for row in final), len(expected))

    def test_inclusive_normalized_count(self):
        script = Path(__file__).resolve().parents[1] / "consensus_creation_main.py"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            samples = root / "input"
            samples.mkdir()
            # A single observation has Q1 = Q3 = 1 and a normalized count of 100.
            (samples / "run.bedrmod").write_text(
                "hs_tRNAAla_AGC\t8\t9\t99990\t0.01\t+\t8\t9\t0,0,0\t50\t100\t1\t5\t10\n"
            )
            out = root / "consensus.bed"
            for threshold, expected in [("0", 1), ("100", 1), ("100.1", 0)]:
                with self.subTest(threshold=threshold):
                    subprocess.run(
                        [sys.executable, str(script), "--input-folder", str(samples),
                         "--out-file", str(out), "--norm-spectral-count", threshold],
                        check=True, stdout=subprocess.PIPE,
                    )
                    rows = [r for r in out.read_text().splitlines() if not r.startswith("#")]
                    self.assertEqual(len(rows), expected)
