"""Tests for src/download_sra.py, with fake prefetch and fasterq-dump on PATH."""

import gzip
import os
import pathlib
import stat
import subprocess
import sys
import tempfile
import textwrap
import unittest


REPOSITORY = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = REPOSITORY / "src" / "download_sra.py"

FAKE_PREFETCH = """\
#!/bin/bash
# prefetch --max-size u --output-directory DIR ACC
echo "$@" >> "$FAKE_LOG"
mkdir -p "$4/$5" && echo sra > "$4/$5/$5.sra"
"""

FAKE_FASTERQ_DUMP = """\
#!/usr/bin/env python3
import os, pathlib, sys
args = sys.argv[1:]
open(os.environ["FAKE_LOG"], "a").write(" ".join(args) + "\\n")
if os.environ.get("FAKE_FAIL"):
    sys.exit(3)
out = pathlib.Path(args[args.index("--outdir") + 1])
acc = pathlib.Path(args[-1]).name.split(".sra")[0]
def write(name, records):
    with open(out / name, "w") as handle:
        for read, seq in records:
            handle.write("@%s.%s %s length=%d\\n%s\\n+%s.%s %s length=%d\\n%s\\n"
                         % (acc, read, read, len(seq), seq, acc, read, read, len(seq), "F" * len(seq)))
if os.environ["FAKE_LAYOUT"] == "paired":
    write(acc + "_1.fastq", [(1, "ACGT"), (2, "GGCC")])
    write(acc + "_2.fastq", [(1, "TTAA"), (2, "CCGG")])
    write(acc + ".fastq", [(3, "AAAA")])          # spot with one mate
else:
    write(acc + ".fastq", [(1, "ACGTAC"), (2, "GGCCTT")])
"""


def read_fastq(path):
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    return [tuple(lines[i:i + 4]) for i in range(0, len(lines), 4)]


class DownloadSraTests(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        self.addCleanup(subprocess.run, ["rm", "-rf", str(self.tmp)])
        bin_dir = self.tmp / "bin"
        bin_dir.mkdir()
        for name, body in (("prefetch", FAKE_PREFETCH), ("fasterq-dump", FAKE_FASTERQ_DUMP)):
            path = bin_dir / name
            path.write_text(body)
            path.chmod(path.stat().st_mode | stat.S_IEXEC)
        self.fastq = self.tmp / "FASTQ"
        self.fastq.mkdir()
        self.log = self.tmp / "calls.log"
        self.env = dict(os.environ, PATH=str(bin_dir) + os.pathsep + os.environ["PATH"],
                        FAKE_LOG=str(self.log))

    def download(self, layout, fail=False):
        env = dict(self.env, FAKE_LAYOUT=layout)
        if fail:
            env["FAKE_FAIL"] = "1"
        return subprocess.run([sys.executable, str(SCRIPT), "SRR9", str(self.fastq), "2"],
                              env=env, capture_output=True, text=True)

    def test_paired_end_mates_are_joined_with_suffixes_and_bare_plus(self):
        result = self.download("paired")
        self.assertEqual(result.returncode, 0, result.stderr)
        records = read_fastq(self.fastq / "SRR9.fastq.gz")
        self.assertEqual([r[0] for r in records],
                         ["@SRR9.1_1 1 length=4", "@SRR9.2_1 2 length=4",
                          "@SRR9.1_2 1 length=4", "@SRR9.2_2 2 length=4"])
        self.assertEqual([r[1] for r in records], ["ACGT", "GGCC", "TTAA", "CCGG"])
        self.assertEqual({r[2] for r in records}, {"+"})
        self.assertEqual(sorted(p.name for p in self.fastq.iterdir()), ["SRR9.fastq.gz"])

    def test_single_end_keeps_names_and_gets_bare_plus(self):
        result = self.download("single")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(read_fastq(self.fastq / "SRR9.fastq.gz"),
                         [("@SRR9.1 1 length=6", "ACGTAC", "+", "FFFFFF"),
                          ("@SRR9.2 2 length=6", "GGCCTT", "+", "FFFFFF")])
        self.assertEqual(sorted(p.name for p in self.fastq.iterdir()), ["SRR9.fastq.gz"])

    def test_fasterq_dump_reads_the_prefetched_file(self):
        self.download("single")
        calls = self.log.read_text().splitlines()
        self.assertTrue(calls[0].startswith("--max-size u --output-directory"), calls)
        self.assertIn("--split-3 --threads 2", calls[1])
        self.assertTrue(calls[1].endswith("SRR9/SRR9.sra"), calls)

    def test_a_failed_download_stops_with_an_error_and_leaves_no_fastq(self):
        result = self.download("single", fail=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("SRR9", result.stderr)
        self.assertIn("fasterq-dump exited with status 3", result.stderr)
        self.assertFalse((self.fastq / "SRR9.fastq.gz").exists())
        self.assertFalse((self.fastq / "SRR9.fastq.gz.partial").exists())


class GeneratedScriptTests(unittest.TestCase):
    def test_init_writes_a_script_that_stops_on_errors(self):
        init = (REPOSITORY / "rules" / "init.smk").read_text()
        self.assertIn('download_file.write("set -euo pipefail" + "\\n")', init)
        self.assertIn("python3 src/download_sra.py ' + RUN + ' FASTQ \"${1:-1}\"", init)
        self.assertNotIn("fastq-dump.2.11.0", init)

    def test_download_env_has_sra_tools_3(self):
        env = (REPOSITORY / "envs" / "download.yaml").read_text()
        self.assertIn("sra-tools=3.", env)
        self.assertIn("python=", env)


if __name__ == "__main__":
    unittest.main()
