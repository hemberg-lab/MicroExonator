"""source_type url: manifest validation, identity, DAG inputs and download staging."""

import bz2
import csv
import functools
import gzip
import hashlib
import http.server
import re
import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path

import yaml

REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY / "src"))
from umbrella_manifest import load_umbrella_manifest  # noqa: E402
from umbrella_stage_reads import stage_run, stage_url  # noqa: E402


HEADER = ("sample_id", "run_id", "biological_replicate_id", "project_id", "batch_id", "group",
          "source_type", "source_1", "source_2", "layout", "strandedness", "reference_id", "include")
MD5_COLUMNS = ("source_md5_1", "source_md5_2")


def row(**changes):
    record = dict(sample_id="sample", run_id="run", biological_replicate_id="rep", project_id="project",
                  batch_id="batch", group="group", source_type="url",
                  source_1="https://example.org/files/R1.fastq.gz", source_2="", layout="SE",
                  strandedness="unstranded", reference_id="ref", include="true")
    record.update(changes)
    return record


def write_manifest(directory, rows, extra=MD5_COLUMNS + ("library_id",)):
    path = Path(directory) / "umbrella.tsv"
    columns = HEADER + tuple(extra)
    path.write_text("\t".join(columns) + "\n" + "".join(
        "\t".join(record.get(column, "") for column in columns) + "\n" for record in rows))
    return path


def fastq(names, plus_name=False):
    """FASTQ text with one read per name (its sequence derived from the name, so
    runs differ); the separator repeats the name when asked."""
    def sequence(name):
        return "".join("ACGT"[int(c, 16) % 4] for c in hashlib.md5(name.encode()).hexdigest()[:8]) + "N"
    return "".join("@{n}\n{s}\n+{p}\n{q}\n".format(n=name, s=sequence(name), p=name if plus_name else "",
                                                     q="I" * 9) for name in names).encode()


def md5(data):
    return hashlib.md5(data).hexdigest()


def read_gz(path):
    with gzip.open(path, "rb") as stream:
        return stream.read()


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


class Server:
    """A local http server over `directory` for the life of a test."""

    def __init__(self, directory):
        handler = functools.partial(Quiet, directory=str(directory))
        self.httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        self.thread = threading.Thread(target=self.httpd.serve_forever, daemon=True)
        self.thread.start()
        self.base = "http://127.0.0.1:{}/".format(self.httpd.server_address[1])

    def close(self):
        self.httpd.shutdown()
        self.httpd.server_close()


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.dir = Path(self.temp.name)

    def load(self, rows, **kwargs):
        return load_umbrella_manifest(write_manifest(self.dir, rows, **kwargs))

    def test_good_urls_are_kept_verbatim_and_never_resolved_as_paths(self):
        url = "https://www.encodeproject.org/files/ENCFF676PFC/@@download/ENCFF676PFC.fastq.gz"
        digest = "0123456789ABCDEF0123456789abcdef"
        run = self.load([row(source_1=url, source_md5_1=digest)]).by_run["run"]
        self.assertEqual((run.source_type, run.source_1, run.source_2), ("url", url, ""))
        self.assertEqual(run.source_md5_1, digest.lower())
        pe = self.load([row(layout="PE", source_1="http://host/a_1.fq", source_2="http://host/a_2.fq")]).by_run["run"]
        self.assertEqual((pe.source_1, pe.source_2), ("http://host/a_1.fq", "http://host/a_2.fq"))

    def test_md5_columns_are_optional(self):
        run = self.load([row()], extra=()).by_run["run"]
        self.assertEqual((run.source_md5_1, run.source_md5_2), ("", ""))

    def test_bad_scheme_or_not_a_url_is_refused(self):
        for source in ("ftp://host/R1.fastq.gz", "file:///data/R1.fastq.gz", "reads/R1.fastq.gz",
                       "https:///R1.fastq.gz", "https://host/R 1.fastq.gz"):
            with self.assertRaisesRegex(ValueError, "must be an http\\(s\\) URL", msg=source):
                self.load([row(source_1=source)])
        with self.assertRaisesRegex(ValueError, "source_2 must be an http"):
            self.load([row(layout="PE", source_2="/data/R2.fastq.gz")])

    def test_bad_md5_is_refused(self):
        for digest in ("abc", "g" * 32, "0" * 33):
            with self.assertRaisesRegex(ValueError, "32 hexadecimal", msg=digest):
                self.load([row(source_md5_1=digest)])
        with self.assertRaisesRegex(ValueError, "source_md5_2 without source_2"):
            self.load([row(source_md5_2="0" * 32)])
        with self.assertRaisesRegex(ValueError, "only for source_type url"):
            self.load([row(source_type="sra", source_1="SRR1", source_md5_1="0" * 32)])

    def test_pe_url_needs_both_mates_and_se_only_one(self):
        with self.assertRaisesRegex(ValueError, "PE url requires source_2"):
            self.load([row(layout="PE")])
        with self.assertRaisesRegex(ValueError, "SE cannot have source_2"):
            self.load([row(source_2="https://host/R2.fastq.gz")])

    def test_url_libraries_merge_and_mixed_sources_are_refused(self):
        rows = [row(sample_id="s1", run_id="ENCFF1", source_1="https://host/1.fastq.gz",
                    source_md5_1="a" * 32, library_id="LIB"),
                row(sample_id="s2", run_id="ENCFF2", source_1="https://host/2.fastq.gz", library_id="LIB")]
        unit = self.load(rows).by_run["LIB"]
        self.assertEqual(unit.members, (("ENCFF1", "https://host/1.fastq.gz", ""),
                                        ("ENCFF2", "https://host/2.fastq.gz", "")))
        self.assertEqual(unit.member_md5, (("a" * 32, ""), ("", "")))
        self.assertEqual(unit.source_md5_1, "a" * 32 + ";")
        mixed = rows[:1] + [row(sample_id="s2", run_id="SRR2", source_type="sra", source_1="SRR2",
                                library_id="LIB")]
        with self.assertRaisesRegex(ValueError, "disagree on source_type"):
            self.load(mixed)

    def test_md5_enters_url_identity_only(self):
        base = self.load([row()]).run_sha256("run")
        self.assertNotEqual(self.load([row(source_md5_1="a" * 32)]).run_sha256("run"), base)
        self.assertNotEqual(self.load([row(source_1="https://example.org/files/other.fastq.gz")]).run_sha256("run"), base)
        self.assertEqual(self.load([row(group="other", sample_id="x")]).run_sha256("run"), base)


# A manifest of sra, fastq and sra-library runs, and its hashes computed at
# 7f14440 (before url runs existed). Adding url support, or the (empty) MD5
# columns, must not change a single byte of them.
LEGACY = [
    ("s1", "SRR1", "b1", "P", "B", "case", "sra", "SRR1", "", "SE", "unstranded", "ref", "true", ""),
    ("s2", "r2", "b2", "P", "B", "case", "fastq", "/data/r2_1.fastq.gz", "/data/r2_2.fastq.gz", "PE",
     "firststrand", "ref", "true", ""),
    ("s3", "SRR3", "b3", "P", "B", "ctrl", "sra", "SRR3", "", "PE", "unstranded", "ref", "true", "LIB3"),
    ("s3", "SRR4", "b3", "P", "B", "ctrl", "sra", "SRR4", "", "PE", "unstranded", "ref", "true", "LIB3"),
]
LEGACY_RUN_SHA256 = {
    "SRR1": "2066efaa65e800eae90dcfb414994f2ee59cd08c8a774a712e7185234f610559",
    "r2": "e95f2a4ab35c46e5d9b17d2c79d87bcea4a4223531c5d925ffac5b5dcc7869a6",
    "LIB3": "3a37f57a377719cfabcccaf4d1907b94c3ddca4c7dc4c55d6b5361cdd621b81d",
}
LEGACY_SHARD_SHA256 = {
    "case": "e8d7318a07e83e4e381884da6281a1ccb38ed5ae4e9979141df2be7605be4d2a",
    "ctrl": "3a37f57a377719cfabcccaf4d1907b94c3ddca4c7dc4c55d6b5361cdd621b81d",
}


class LegacyIdentityTests(unittest.TestCase):
    def check(self, columns, rows):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "m.tsv"
            path.write_text("\t".join(columns) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
            manifest = load_umbrella_manifest(path)
            for run_id, digest in LEGACY_RUN_SHA256.items():
                self.assertEqual(manifest.run_sha256(run_id), digest, run_id)
            for group, digest in LEGACY_SHARD_SHA256.items():
                self.assertEqual(manifest.shard_sha256("ref", "P", group, "B"), digest, group)
            return manifest

    def test_unchanged_manifest_hashes_byte_identically(self):
        manifest = self.check(HEADER + ("library_id",), LEGACY)
        self.assertNotIn("source_md5_1", manifest.by_run["SRR1"].metadata)

    def test_empty_md5_columns_leave_sra_and_fastq_hashes_alone(self):
        self.check(HEADER + ("library_id",) + MD5_COLUMNS, [r + ("", "") for r in LEGACY])


def smk_functions(*names):
    """Compile the named top-level functions of rules/umbrella_inputs.smk."""
    text = (REPOSITORY / "rules/umbrella_inputs.smk").read_text()
    blocks = []
    for name in names:
        match = re.search(r"^def {}\(.*?(?=^\S)".format(name), text, re.S | re.M)
        blocks.append(match.group(0))
    return "\n".join(blocks)


class SourcesTests(unittest.TestCase):
    def test_url_runs_have_no_input_files(self):
        from umbrella_manifest import REMOTE_SOURCES
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "local.fastq.gz").write_bytes(b"")
            manifest = load_umbrella_manifest(write_manifest(tmp, [
                row(),
                row(sample_id="pe", run_id="pe", layout="PE", source_1="https://h/1.fq.gz",
                    source_2="https://h/2.fq.gz", source_md5_2="b" * 32),
                row(sample_id="l1", run_id="l1", library_id="LIB"),
                row(sample_id="l2", run_id="l2", source_1="https://h/x.fq.gz", library_id="LIB"),
                row(sample_id="loc", run_id="loc", source_type="fastq", source_1="local.fastq.gz")]))

            class WorkflowError(Exception):
                pass
            namespace = dict(UMBRELLA_MANIFEST=manifest, REMOTE_SOURCES=REMOTE_SOURCES,
                             WorkflowError=WorkflowError)
            exec(smk_functions("umbrella_run", "umbrella_sources"), namespace)

            def wildcards(run_id):
                from types import SimpleNamespace
                return SimpleNamespace(run_id=run_id, reference_id="ref", project_id="project",
                                       batch_id="batch")
            for run_id in ("run", "pe", "LIB"):
                self.assertEqual(namespace["umbrella_sources"](wildcards(run_id)), [], run_id)
            # local FASTQ still declares its file
            self.assertEqual(namespace["umbrella_sources"](wildcards("loc")),
                             [str((Path(tmp) / "local.fastq.gz").resolve())])

    def test_url_staging_takes_a_download_slot(self):
        text = (REPOSITORY / "rules/umbrella_inputs.smk").read_text()
        for rule in ("umbrella_stage_reads", "umbrella_stage_single"):
            body = re.search(r"^rule {}:(.*?)(?=^rule |\Z)".format(rule), text, re.S | re.M).group(1)
            self.assertIn("source_type in REMOTE_SOURCES else 0", body)
            self.assertIn("retries: 2", body)

    def test_inputs_env_declares_curl(self):
        env = yaml.safe_load((REPOSITORY / "envs/umbrella-inputs.yaml").read_text())
        self.assertTrue(any(str(dep).split("=")[0] == "curl" for dep in env["dependencies"]))


class StageUrlTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.dir = Path(temp.name)
        self.www = self.dir / "www"
        self.www.mkdir()
        self.server = Server(self.www)
        self.addCleanup(self.server.close)
        self.scratch = self.dir / "scratch"

    def publish(self, name, data, compress=None):
        payload = {"gz": gzip.compress, "bz2": bz2.compress, None: lambda d: d}[compress](data)
        (self.www / name).write_bytes(payload)
        return self.server.base + name, md5(payload)

    def stage(self, rows, run_id, paired=False):
        manifest = write_manifest(self.dir, rows)
        r1 = self.dir / "out" / run_id / "R1.fastq.gz"
        r2 = self.dir / "out" / run_id / "R2.fastq.gz" if paired else None
        stage_run(manifest, run_id, r1, r2, tmpdir=str(self.scratch))
        return r1, r2

    def test_single_end_download_is_checked_cleaned_and_written_not_linked(self):
        url, digest = self.publish("ENCFF1.fastq.gz", fastq(["a", "b"], plus_name=True), "gz")
        r1, _ = self.stage([row(source_1=url, source_md5_1=digest.upper())], "run")
        self.assertFalse(r1.is_symlink())
        self.assertEqual(read_gz(r1), fastq(["a", "b"]))   # "+name" became "+"
        self.assertEqual(list(self.scratch.iterdir()), [])  # the download is gone

    def test_paired_end_plain_and_bz2_mates(self):
        url_1, _ = self.publish("p_1.fastq", fastq(["p/1"]))
        url_2, digest_2 = self.publish("p_2.fastq.bz2", fastq(["p/2"]), "bz2")
        r1, r2 = self.stage([row(layout="PE", source_1=url_1, source_2=url_2, source_md5_2=digest_2)],
                            "run", paired=True)
        self.assertEqual((read_gz(r1), read_gz(r2)), (fastq(["p/1"]), fastq(["p/2"])))
        self.assertFalse(r1.is_symlink() or r2.is_symlink())

    def test_md5_mismatch_fails_clearly(self):
        url, _ = self.publish("bad.fastq.gz", fastq(["a"]), "gz")
        with self.assertRaisesRegex(ValueError, "MD5 mismatch for .*bad.fastq.gz: expected 0{32}"):
            self.stage([row(source_1=url, source_md5_1="0" * 32)], "run")
        self.assertFalse((self.dir / "out/run/R1.fastq.gz").exists())
        self.assertEqual(list(self.scratch.iterdir()), [])

    def test_missing_file_fails_the_job(self):
        with self.assertRaises(subprocess.CalledProcessError):
            stage_url(self.server.base + "absent.fastq.gz", self.dir, "R1")

    def test_two_run_library_is_merged_in_run_order(self):
        url_1, digest_1 = self.publish("ENCFF1.fastq.gz", fastq(["one"], plus_name=True), "gz")
        url_2, digest_2 = self.publish("ENCFF2.fastq.gz", fastq(["two"]), "gz")
        rows = [row(sample_id="s2", run_id="ENCFF2", source_1=url_2, source_md5_1=digest_2, library_id="LIB"),
                row(sample_id="s1", run_id="ENCFF1", source_1=url_1, source_md5_1=digest_1, library_id="LIB")]
        r1, _ = self.stage(rows, "LIB")
        self.assertFalse(r1.is_symlink())
        self.assertEqual(read_gz(r1), fastq(["one", "two"]))
        self.assertEqual(list(self.scratch.iterdir()), [])

    def test_library_member_md5_mismatch_fails(self):
        url_1, digest_1 = self.publish("ENCFF1.fastq.gz", fastq(["one"]), "gz")
        url_2, _ = self.publish("ENCFF2.fastq.gz", fastq(["two"]), "gz")
        rows = [row(sample_id="s1", run_id="ENCFF1", source_1=url_1, source_md5_1=digest_1, library_id="LIB"),
                row(sample_id="s2", run_id="ENCFF2", source_1=url_2, source_md5_1="f" * 32, library_id="LIB")]
        with self.assertRaisesRegex(ValueError, "MD5 mismatch for .*ENCFF2"):
            self.stage(rows, "LIB")


class DownstreamTests(unittest.TestCase):
    def test_comparison_preflight_accepts_url_runs(self):
        from comparison_preflight import preflight
        with tempfile.TemporaryDirectory() as tmp:
            rows = [row(sample_id=r, run_id=r, biological_replicate_id=r, group=g,
                        source_1="https://h/{}.fastq.gz".format(r))
                    for r, g in (("a1", "A"), ("a2", "A"), ("b1", "B"))]
            rows += [row(sample_id="b2", run_id="b2x", biological_replicate_id="b2", group="B",
                         source_1="https://h/b2x.fastq.gz", library_id="b2"),
                     row(sample_id="b2", run_id="b2y", biological_replicate_id="b2", group="B",
                         source_1="https://h/b2y.fastq.gz", library_id="b2")]
            manifest = load_umbrella_manifest(write_manifest(tmp, rows))
            result = preflight(manifest, {"comparison_id": "c", "project_id": "project",
                                          "group_a": "A", "group_b": "B", "exclude": []})
            self.assertTrue(result["inference_supported"], result["reasons"])
            self.assertEqual(result["library_members"], {"b2": ["b2x", "b2y"]})

    def test_continuation_accepts_url_runs(self):
        from tests.test_umbrella_continuation import ContinuationTests
        from umbrella_continuation import compose
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            args = ContinuationTests.fixture(self, root)
            with args["additional_manifest"].open() as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                columns, rows = reader.fieldnames + ["source_md5_1"], list(reader)
            for number, record in enumerate(rows):
                record.update(source_type="url", source_1="https://h/{}.fastq.gz".format(record["run_id"]),
                              source_md5_1="{:032x}".format(number))
            with args["additional_manifest"].open("w") as stream:
                writer = csv.DictWriter(stream, columns, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            result = compose(root, root / "continuation", **args)
            self.assertEqual((result["raw_runs"], result["processing_inputs"]), (8, 8))
            self.assertEqual(result["old_processing_identities_unchanged"], 4)
            combined = load_umbrella_manifest(root / "continuation/manifest.tsv").by_run["SRR2000"]
            self.assertEqual((combined.source_type, combined.source_1, combined.source_md5_1),
                             ("url", "https://h/SRR2000.fastq.gz", "0" * 32))


if __name__ == "__main__":
    unittest.main()
