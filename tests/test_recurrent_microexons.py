import pathlib
import subprocess
import sys
import tempfile
import unittest

SCRIPT = pathlib.Path(__file__).resolve().parents[1] / "src" / "recurrent_microexons.py"


def read_line(read, junction, sequence):
    # the 16 columns of ME_filter1.py; only the junction and the sequence matter here
    return " ".join([read, "ACGT", "IIII", junction + "|tx|100_100|50M", "50", "None", "None", "False",
                     str(len(sequence)), sequence, "1", "80", "0", "coords", "80", "0"]) + "\n"


def table_row(name, junctions, sequence):
    return "\t".join([name, "tx", "3", ",".join(junctions), "3", str(len(sequence)), sequence,
                      "1", "80", "0", "0.01", name + "|80|0"]) + "\n"


class RecurrentMicroexonTests(unittest.TestCase):

    TABLE = [
        table_row("one_file", ["chr1:10+90"], "CAG"),
        table_row("two_files", ["chr1:10+90"], "CAGA"),
        # same microexon in two host introns, each seen in a different file
        table_row("two_introns", ["chr2:10+90", "chr2:10+95"], "A"),
    ]
    FILES = [
        # repeated reads of one file count once; a broken line is ignored
        [read_line("r1", "chr1:10+90", "CAG"), read_line("r2", "chr1:10+90", "CAG"),
         read_line("r3", "chr1:10+90", "CAGA"), read_line("r4", "chr2:10+90", "A")],
        [read_line("r5", "chr1:10+90", "CAGA"), read_line("r6", "chr2:10+95", "A"),
         "r7 ACGT IIII chr1:10+90|tx|100_100|50M CAG\n"],
    ]

    def run_script(self, min_files):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            (tmp / "table").write_text("".join(self.TABLE))
            paths = []
            for number, lines in enumerate(self.FILES):
                paths.append(tmp / "s{}.sam.row_ME.filter1".format(number))
                paths[-1].write_text("".join(lines))
            return subprocess.run([sys.executable, str(SCRIPT), str(tmp / "table"), str(min_files)] + [str(p) for p in paths],
                                  text=True, capture_output=True, check=True)

    def test_one_file_keeps_the_table_unchanged(self):
        self.assertEqual(self.run_script(1).stdout, "".join(self.TABLE))

    def test_counts_files_not_reads_and_joins_host_introns(self):
        result = self.run_script(2)
        self.assertEqual(result.stdout, "".join(self.TABLE[1:]))
        self.assertIn("2 of 3 discovered microexons", result.stderr)

    def test_a_threshold_above_the_number_of_files_keeps_nothing(self):
        self.assertEqual(self.run_script(3).stdout, "")


if __name__ == "__main__":
    unittest.main()
