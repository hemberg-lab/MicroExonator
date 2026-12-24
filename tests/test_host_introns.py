"""Tests for quantifying discovered microexons on every host intron."""

import pathlib
import subprocess
import sys
import tempfile
import unittest

REPOSITORY = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY / "src"))

from host_introns import drop_shared, introns_to_add, with_added_introns  # noqa: E402
from tests.test_synthetic_skip_tags import PIPELINE_AVAILABLE, _genome  # noqa: E402


def intron(start, end, strand="+"):
    return "\t".join(["chr1", str(start), str(end), "SJ", "0", strand])


class IntronSelectionTests(unittest.TestCase):
    def test_only_missing_introns_with_room_for_the_splice_sites_are_added(self):
        containing = [
            intron(350, 1000), intron(200, 1000), intron(200, 1000),
            intron(498, 1000), intron(499, 1000), intron(200, 514), intron(200, 513),
        ]
        added = introns_to_add(500, 512, {"chr1:200+1000"}, containing)
        self.assertEqual([j for j, _ in added], ["chr1:200+514", "chr1:350+1000", "chr1:498+1000"])

    def test_introns_shared_with_a_microexon_of_the_same_sequence_are_not_added(self):
        additions = {"m1": [("j1", ""), ("j2", ""), ("j3", "")], "m2": [("j2", "")], "m3": [("j3", "")]}
        sequences = {"m1": "G", "m2": "G", "m3": "A", "annotated": "G"}
        listed = {"m1": ["j0"], "m2": ["j9"], "m3": ["j8"], "annotated": {"j1"}}
        self.assertEqual(
            drop_shared(additions, sequences, listed),
            {"m1": [("j3", "")], "m2": [], "m3": [("j3", "")]},
        )

    def test_added_junctions_have_no_discovery_reads(self):
        row = ["m", "tx", "7", "a,b", "4,3"] + ["x"] * 7
        self.assertEqual(with_added_introns(row, ["c", "d"])[3:5], ["a,b,c,d", "4,3,0,0"])
        self.assertEqual(row[3], "a,b")


@unittest.skipUnless(PIPELINE_AVAILABLE, "requires Biopython, pybedtools and pyBigWig")
class DiscoveredMicroexonTests(unittest.TestCase):
    """m1 (500-512) was discovered on 200-1000 only; 350-1000 also contains it."""

    def run_script(self, strand="+", annotate_m1=False, extra=None, listed=None):
        genome = _genome()
        if strand == "-":
            genome = list(genome)
            for position, bases in ((498, "AC"), (512, "CT")):
                genome[position:position + 2] = list(bases)
            genome = "".join(genome)
        transcripts = {"tx_a": [(100, 200), (1000, 1100)], "tx_b": [(300, 350), (1000, 1100)]}
        transcripts.update(extra or {})
        if annotate_m1:
            transcripts["tx_inc"] = [(100, 200), (500, 512), (1000, 1100)]
        sequence = genome[500:512]
        if strand == "-":
            sequence = self.reverse(sequence)
        first = listed or "chr1:200{}1000".format(strand)
        microexon = "chr1_{}_500_512".format(strand)
        row = [microexon, "tx_a", "4", first, "4", "12", sequence, "1", "80", "0", "0", microexon + "|80|0"]
        with tempfile.TemporaryDirectory() as directory:
            workdir = pathlib.Path(directory)
            (workdir / "data").mkdir()
            (workdir / "genome.fa").write_text(">chr1\n" + genome + "\n")
            (workdir / "annotation.bed12").write_text("".join(
                "\t".join(map(str, [
                    "chr1", e[0][0], e[-1][1], name, 0, strand, e[0][0], e[-1][1], 0, len(e),
                    ",".join(str(b - a) for a, b in e), ",".join(str(a - e[0][0]) for a, b in e),
                ])) + "\n" for name, e in transcripts.items()))
            (workdir / "empty.bed").write_text("")
            # discovery can list the same row twice
            (workdir / "discovered").write_text(("\t".join(row) + "\n") * 2)
            (workdir / "ME_TAGs.fa").write_text(">{}|tx_a|100_100\nACGT\n".format(first))
            pwm = REPOSITORY / "PWM" / "Mouse"
            result = subprocess.run(
                [sys.executable, str(REPOSITORY / "src" / "Get_annotated_microexons.py"),
                 "genome.fa", "discovered", "annotation.bed12",
                 str(pwm / "mm10_GT_AG_U2_5.good.matrix"), str(pwm / "mm10_GT_AG_U2_3.good.matrix"),
                 "NA", "30", "empty.bed", "ME_TAGs.fa", "100", "data/discovered.ME_centric"],
                cwd=workdir, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            lines = (workdir / "data" / "ME_canonical_SJ_tags.DB.fa").read_text().splitlines()
            table = [l.split("\t") for l in (workdir / "data" / "discovered.ME_centric").read_text().splitlines()]
        return dict(zip(lines[0::2], lines[1::2])), table, genome, row

    @staticmethod
    def reverse(sequence):
        return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    def test_the_other_host_intron_gets_inclusion_and_skipping_tags(self):
        for strand in "+-":
            with self.subTest(strand=strand):
                tags, table, genome, row = self.run_script(strand)
                other = "chr1:350{}1000".format(strand)
                self.assertEqual(table, [row[:3] + [row[3] + "," + other, "4,0"] + row[5:]])
                included = genome[300:350] + genome[500:512] + genome[1000:1100]
                skipped = genome[300:350] + genome[1000:1100]
                sides = ("50", "100")
                if strand == "-":
                    included, skipped, sides = self.reverse(included), self.reverse(skipped), sides[::-1]
                own = [genome[100:200], genome[500:512], genome[1000:1100]]
                own = "".join(own) if strand == "+" else self.reverse("".join(own))
                self.assertEqual(tags, {
                    ">{}|tx_a|100_{}_100".format(row[3], row[6]): own,
                    ">{}|tx_a|{}_{}_{}".format(other, sides[0], row[6], sides[1]): included,
                    ">{}|tx_a|{}_{}".format(other, *sides): skipped,
                })

    def test_discovered_microexon_next_to_an_annotated_one_gets_the_path_through_it(self):
        # m1 was found on 200-600, where the 9 nt microexon m2 (600-609) starts.
        # The Round1 tag of that junction only had the path of tx_long.
        tags, table, genome, row = self.run_script(
            extra={"tx_long": [(100, 200), (600, 660), (1000, 1100)], "tx_m2": [(100, 200), (600, 609), (1000, 1100)]},
            listed="chr1:200+600")
        through_m2 = genome[100:200] + genome[500:512] + genome[600:609] + genome[1000:1091]
        sequences = [s for name, s in tags.items() if name.startswith(">chr1:200+600|") and row[6] in name]
        self.assertEqual(len(sequences), 2)
        self.assertIn(through_m2, sequences)

    def test_annotated_microexons_keep_their_own_entry(self):
        tags, table, genome, row = self.run_script(annotate_m1=True)
        self.assertEqual(table, [row])
        self.assertEqual(sum("|50_" in name and name.count("_") == 3 for name in tags), 1)


if __name__ == "__main__":
    unittest.main()
