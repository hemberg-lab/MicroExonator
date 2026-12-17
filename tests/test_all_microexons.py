"""Tests for the unfiltered microexon list used by delta_microexons : all."""

import pathlib
import subprocess
import sys
import tempfile
import unittest


SCRIPT = pathlib.Path(__file__).resolve().parents[1] / "src" / "all_microexons.py"


class AllMicroexonsTests(unittest.TestCase):
    def run_script(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            table = pathlib.Path(tmp) / "TOTAL.ME_centric.txt"
            table.write_text(text)
            return subprocess.run([sys.executable, str(SCRIPT), str(table)], text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def test_every_row_is_kept_under_a_header(self):
        rows = ["\t".join([me, "tx1"] + ["0"] * 10) for me in ("chr1_+_10_20", "chr2_-_30_33")]
        lines = self.run_script("\n".join(rows) + "\n").stdout.splitlines()
        self.assertEqual(lines[0].split("\t")[:2], ["ME", "Transcript"])
        self.assertEqual(lines[1:], rows)

    def test_an_unexpected_table_is_refused(self):
        result = self.run_script("chr1_+_10_20\ttx1\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected 12 columns", result.stderr)


if __name__ == "__main__":
    unittest.main()
