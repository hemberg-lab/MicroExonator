"""Stage one umbrella run's native FASTQ reads under a rule-local Conda env."""

import argparse
import bz2
import gzip
import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit

from umbrella_manifest import load_umbrella_manifest


# Every staged FASTQ is cleaned in one streaming pass while it is compressed:
#
# - The separator line becomes a bare "+". fasterq-dump repeats the read name
#   there ("+SRR1.1 ..."), and Whippet 1.6 then fails on any read that
#   contains N ("Cannot encode 78 to DNAAlphabet{2}"; its author: Whippet only
#   accepts the standard four-line FASTQ). Tested on the hg38 pilot: "+name"
#   with N reads crashes in single- and paired-end mode; a bare "+" with the
#   same N reads runs. Legacy fastq-dump --defline-qual '+' wrote it bare too.
# - Header lines keep printable ASCII only: any other byte (non-ASCII letters
#   in submitter read names, tabs, control characters) becomes "_". Such
#   names have crashed Bowtie and other tools downstream (the reason for the
#   legacy validate_fastq rule), and a tab breaks SAM files.
#
# awk runs in the C locale, so it works on bytes whatever the encoding.
CLEAN_FASTQ = ["awk", 'NR % 4 == 1 { gsub(/[^ -~]/, "_") } NR % 4 == 3 { print "+"; next } { print }']
CLEAN_ENV = dict(os.environ, LC_ALL="C")
# local .gz inputs are linked unless the first records need cleaning
SAMPLE_RECORDS = 10000


class CleanGzipWriter:
    """One cleaned (CLEAN_FASTQ), gzip-compressed FASTQ file fed from one or more streams.

    pigz compresses when available, gzip otherwise. Several inputs (the runs of
    a library) become one ordinary single-member gzip file.
    """

    def __init__(self, destination, threads=1):
        pigz = shutil.which("pigz")
        self.compress = [pigz, "-p", str(max(1, threads)), "-c"] if pigz else ["gzip", "-c"]
        self.outgoing = open(destination, "wb")
        self.rewrite = subprocess.Popen(CLEAN_FASTQ, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                        env=CLEAN_ENV)
        self.packer = subprocess.Popen(self.compress, stdin=self.rewrite.stdout, stdout=self.outgoing)
        self.rewrite.stdout.close()   # packer owns the read end now

    def add(self, incoming):
        shutil.copyfileobj(incoming, self.rewrite.stdin, 1024 * 1024)

    def close(self):
        try:
            self.rewrite.stdin.close()
            for process, name in ((self.rewrite, "awk"), (self.packer, self.compress[0])):
                if process.wait() != 0:
                    raise subprocess.CalledProcessError(process.returncode, name)
        finally:
            self.outgoing.close()


def _gzip_stream(incoming, destination, threads):
    """Write a binary FASTQ stream to destination as gzip, cleaned (CLEAN_FASTQ)."""
    writer = CleanGzipWriter(destination, threads)
    try:
        writer.add(incoming)
    finally:
        writer.close()


def compress_fastq(source, destination, threads=1):
    """gzip an uncompressed FASTQ, then delete it so the disk peak stays low."""
    with open(source, "rb") as incoming:
        _gzip_stream(incoming, destination, threads)
    Path(source).unlink()


def _is_clean(path, records=SAMPLE_RECORDS):
    """True when the first `records` records need no cleaning: bare "+" lines
    and printable-ASCII headers. Read names follow one pattern per run, so a
    sample is enough to decide; a file that fails is cleaned in full."""
    with gzip.open(path, "rb") as stream:
        for number in range(records * 4):
            line = stream.readline()
            if not line:
                break
            line = line.rstrip(b"\r\n")
            if number % 4 == 0 and any(byte < 0x20 or byte > 0x7E for byte in line):
                return False
            if number % 4 == 2 and line != b"+":
                return False
    return True


def stage_local_fastq(source, destination, threads=1):
    """Link gzip inputs that need no cleaning; clean and rewrite everything else."""
    source = Path(source)
    destination = Path(destination)
    if source.suffix == ".gz" and _is_clean(source):
        destination.symlink_to(source)
        return
    opener = {".gz": gzip.open, ".bz2": bz2.open}.get(source.suffix, open)
    with opener(source, "rb") as incoming:
        _gzip_stream(incoming, destination, threads)


def _sra_reads(work, accession, paired):
    """FASTQ files fasterq-dump --split-3 wrote for one accession.

    --split-3 keeps _1/_2 in step (spots with one mate go to <acc>.fastq,
    which a paired run ignores); a single-end run is <acc>.fastq.
    """
    mates = [work / (accession + "_1.fastq"), work / (accession + "_2.fastq")]
    single = work / (accession + ".fastq")
    if paired:
        missing = [str(path.name) for path in mates if not path.is_file()]
        if missing:
            raise FileNotFoundError("{} gave no {}: is the run paired-end in SRA?".format(
                accession, ", ".join(missing)))
        if single.is_file():
            single.unlink()   # unpaired spots; not used
        return mates
    if single.is_file():
        return [single]
    if mates[0].is_file() and not mates[1].is_file():
        return [mates[0]]
    raise FileNotFoundError("{} gave no single-end FASTQ: is the run single-end in SRA?".format(accession))


def stage_sra(accession, work, paired, threads=1):
    """Download with prefetch, dump with fasterq-dump; returns the FASTQ paths."""
    subprocess.run(["prefetch", "--max-size", "u", "-O", str(work), accession], check=True)
    downloaded = sorted((work / accession).glob(accession + ".sra*")) if (work / accession).is_dir() else []
    source = str(downloaded[0]) if downloaded else accession
    subprocess.run(["fasterq-dump", "--split-3", "--threads", str(max(1, threads)),
                    "--temp", str(work), "-O", str(work), source], check=True)
    if (work / accession).is_dir():
        shutil.rmtree(work / accession)   # the .sra is not needed once dumped
    return _sra_reads(work, accession, paired)


def _url_suffix(url):
    """The compression suffix of a URL's file name: ".gz", ".bz2" or "" (plain FASTQ)."""
    suffix = PurePosixPath(unquote(urlsplit(url).path)).suffix.lower()
    return suffix if suffix in (".gz", ".bz2") else ""


def file_md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stage_url(url, work, name, md5=""):
    """Download one FASTQ file from an http(s) URL into `work`; returns its path.

    curl retries transient failures; any HTTP error fails the job (and
    Snakemake's retries start the run again). When `md5` is given the
    download must match it. The file keeps the URL's compression suffix so
    the clean-and-gzip path opens it correctly.
    """
    target = Path(work) / (name + ".fastq" + _url_suffix(url))
    subprocess.run(["curl", "-fsSL", "--retry", "5",
                    "-o", str(target), url], check=True)
    if md5:
        actual = file_md5(target)
        if actual != md5.lower():
            target.unlink()
            raise ValueError("MD5 mismatch for {}: expected {}, downloaded file has {}; the "
                             "download is corrupt or the manifest's source_md5 is wrong".format(
                                 url, md5.lower(), actual))
    return target


def _stage_url_sources(sources, md5s, work, paired):
    """Download a url run's mates (one or two) into `work`; returns their paths."""
    count = 2 if paired else 1
    return [stage_url(url, work, "R{}".format(mate), md5)
            for mate, (url, md5) in enumerate(zip(sources[:count], md5s[:count]), start=1)]


# reads compared to spot a duplicate submission (the same reads under another
# run accession): the first records' sequences, names ignored
FINGERPRINT_RECORDS = 100000


def _open_fastq(path):
    path = Path(path)
    return {".gz": gzip.open, ".bz2": bz2.open}.get(path.suffix, open)(path, "rb")


def fingerprint(path, records=FINGERPRINT_RECORDS):
    digest = hashlib.sha256()
    with _open_fastq(path) as stream:
        for number in range(records * 4):
            line = stream.readline()
            if not line:
                break
            if number % 4 == 1:
                digest.update(line.rstrip(b"\r\n") + b"\n")
    return digest.hexdigest()


def stage_library(record, targets, threads=1, scratch=None):
    """Merge a library's runs (record.members) into one R1 and, for PE, one R2.

    Runs are appended in run order, both mates of a run together, so pairs stay
    in step; SRA runs are dumped one at a time (disk peak: one run). Two runs
    whose first reads are identical are refused as a duplicate submission.
    """
    writers = [CleanGzipWriter(target, threads) for target in targets]
    seen = {}
    member_md5 = record.member_md5 or (("", ""),) * len(record.members)
    try:
        for (run_id, source_1, source_2), md5s in zip(record.members, member_md5):
            with tempfile.TemporaryDirectory(dir=str(scratch or targets[0].parent),
                                             prefix="stage_{}_".format(run_id)) as work_name:
                if record.source_type == "sra":
                    sources = stage_sra(source_1, Path(work_name), len(targets) == 2, threads)
                elif record.source_type == "url":
                    # one member downloaded at a time; its temp dir goes with it
                    sources = _stage_url_sources((source_1, source_2), md5s,
                                                 Path(work_name), len(targets) == 2)
                else:
                    sources = [source_1] + ([source_2] if len(targets) == 2 else [])
                print_ = fingerprint(sources[0])
                if print_ in seen:
                    raise ValueError("library {}: runs {} and {} have identical reads, a duplicate "
                                     "submission rather than lanes".format(record.run_id, seen[print_], run_id))
                seen[print_] = run_id
                for source, writer in zip(sources, writers):
                    with _open_fastq(source) as incoming:
                        writer.add(incoming)
    finally:
        for writer in writers:
            writer.close()


def processed_outputs(record):
    """Kept outputs that exist once a run is fully processed (paths from the workflow root)."""
    shard = "{}/{}/{}/{}".format(record.reference_id, record.project_id, record.group, record.batch_id)
    return [record.work_dir + "/reads.valid", record.work_dir + "/whippet/quant.psi.gz",
            "qc/{}.qc.tsv.gz".format(shard), "splicing/{}.microexonator.tsv.gz".format(shard),
            "splicing/{}.whippet.tsv.gz".format(shard)]


def stage_run(manifest_path, run_id, r1, r2=None, threads=1, tmpdir=None, allow_restage=False):
    manifest = load_umbrella_manifest(manifest_path)
    record = manifest.by_run[run_id]
    if not record.include:
        raise ValueError("umbrella run_id is excluded: {}".format(run_id))
    if not allow_restage and all(Path(path).exists() for path in processed_outputs(record)):
        # Every umbrella output of this run is kept, so nothing should need its
        # reads again: something upstream changed. Refuse before downloading.
        raise RuntimeError(
            "run {} is already fully processed, but a job asked for its reads again, which "
            "would {} it. Usually a rule, parameter or input upstream changed; "
            "`snakemake -n -r quant_umbrella` shows why. To reprocess on purpose, set "
            "umbrella_allow_restage: true".format(
                run_id, "download" if record.source_type in ("sra", "url") else "restage"))
    if (record.layout == "PE") != (r2 is not None):
        raise ValueError("output mate count does not match {} layout".format(record.layout))

    targets = [Path(r1)] + ([Path(r2)] if r2 is not None else [])
    targets[0].parent.mkdir(parents=True, exist_ok=True)
    tmpdir = os.path.expandvars(tmpdir) if tmpdir else None
    if record.members:
        scratch = Path(tmpdir) if tmpdir and "$" not in tmpdir else targets[0].parent
        scratch.mkdir(parents=True, exist_ok=True)
        stage_library(record, targets, threads, scratch)
        return
    if record.source_type == "fastq":
        sources = [record.source_1] + ([record.source_2] if r2 is not None else [])
        for source, target in zip(sources, targets):
            stage_local_fastq(source, target, threads)
        return

    # Uncompressed reads live here only until each is gzipped; point tmpdir at
    # node-local scratch to keep them off the shared file system.
    # tmpdir may name an environment variable, e.g. "$TMPDIR" for the per-job
    # node-local disk PBS provides; it is expanded here, on the node. Unset or
    # unexpanded, the run's work directory is used.
    scratch = Path(tmpdir) if tmpdir and "$" not in tmpdir else targets[0].parent
    scratch.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(scratch), prefix="stage_{}_".format(run_id)) as work_name:
        work = Path(work_name)
        if record.source_type == "url":
            # Downloaded files live in the temp dir, so the staged reads are
            # always written (cleaned and gzipped), never linked to them.
            sources = _stage_url_sources((record.source_1, record.source_2),
                                         (record.source_md5_1, record.source_md5_2), work, r2 is not None)
            for source, target in zip(sources, targets):
                with _open_fastq(source) as incoming:
                    _gzip_stream(incoming, target, threads)
                source.unlink()   # free the scratch copy as soon as it is staged
            return
        if record.source_type == "sra":
            sources = stage_sra(record.source_1, work, r2 is not None, threads)
        elif r2 is not None:
            sources = [work / "R1.fastq", work / "R2.fastq"]
            sorted_bam = work / "name_sorted.bam"
            subprocess.run(["samtools", "sort", "-n", "-@", str(max(1, threads)),
                            "-T", str(work / "sort"), "-o", str(sorted_bam),
                            record.source_1], check=True)
            subprocess.run(["samtools", "fastq", "-@", str(max(1, threads)),
                            "-1", str(sources[0]), "-2", str(sources[1]),
                            "-0", os.devnull, "-s", os.devnull,
                            "-n", "-F", "0x900", str(sorted_bam)], check=True)
            sorted_bam.unlink()
        else:
            sources = [work / "R1.fastq"]
            with sources[0].open("wb") as stream:
                subprocess.run(["samtools", "fastq", "-@", str(max(1, threads)), "-F", "0x900",
                                record.source_1], stdout=stream, check=True)
        for source, target in zip(sources, targets):
            if not source.is_file():
                raise FileNotFoundError("missing FASTQ from {}: {}".format(record.run_id, source))
            compress_fastq(source, target, threads)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--r1", required=True)
    parser.add_argument("--r2")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--tmpdir", help="scratch for uncompressed reads (default: next to the outputs)")
    parser.add_argument("--allow-restage", action="store_true",
                        help="stage a run even when all its outputs are kept already")
    args = parser.parse_args(argv)
    stage_run(args.manifest, args.run_id, args.r1, args.r2, args.threads, args.tmpdir,
              args.allow_restage)


if __name__ == "__main__":
    main()
