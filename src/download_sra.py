"""Download one SRA run and write it as FASTQ/<accession>.fastq.gz.

Usage: download_sra.py <accession> <fastq_dir> [threads]

The run is fetched with prefetch and converted with fasterq-dump --split-3
(sra-tools 3). The layout is read from what fasterq-dump writes:

- <acc>_1.fastq and <acc>_2.fastq: paired-end. The mates are joined into one
  file by src/concat_mates.sh, which appends _1 and _2 to the read names.
  Spots with only one mate (<acc>.fastq) are left out.
- <acc>.fastq, or <acc>_1.fastq alone: single-end.

Every record gets a bare "+" separator line, as the earlier
fastq-dump --defline-qual '+' wrote it; Whippet and Biopython need it.

Work files go to <fastq_dir>/<acc>.sra_tmp, which is removed once the run is
written. The output is written under a temporary name and renamed at the end,
so a failed download never leaves a truncated <acc>.fastq.gz behind. Any
failure exits with a non-zero status and a message naming the accession.
"""

import os
import pathlib
import shutil
import subprocess
import sys

CONCAT_MATES = pathlib.Path(__file__).resolve().parent / "concat_mates.sh"
BARE_PLUS = "NR % 4 == 3 { $0 = \"+\" } { print }"


def fail(accession, message):
    sys.exit("download_sra.py: {}: {}".format(accession, message))


def run(accession, command):
    try:
        subprocess.run(command, check=True)
    except FileNotFoundError:
        fail(accession, "{} is not installed (envs/download.yaml provides it)".format(command[0]))
    except subprocess.CalledProcessError as error:
        fail(accession, "{} exited with status {}".format(command[0], error.returncode))


def fetch(accession, work, threads):
    """prefetch + fasterq-dump into work; returns the FASTQ files written."""
    run(accession, ["prefetch", "--max-size", "u", "--output-directory", str(work), accession])
    folder = work / accession
    downloaded = sorted(folder.glob(accession + ".sra*")) if folder.is_dir() else []
    source = str(downloaded[0]) if downloaded else accession
    run(accession, ["fasterq-dump", "--split-3", "--threads", str(threads),
                    "--temp", str(work), "--outdir", str(work), source])
    if folder.is_dir():
        shutil.rmtree(folder)  # the .sra is not needed once dumped
    mates = [work / (accession + "_1.fastq"), work / (accession + "_2.fastq")]
    single = work / (accession + ".fastq")
    if mates[0].is_file() and mates[1].is_file():
        return mates
    if single.is_file():
        return [single]
    if mates[0].is_file():
        return [mates[0]]
    fail(accession, "fasterq-dump wrote no FASTQ file")


def compress_command(threads):
    if shutil.which("pigz"):
        return ["pigz", "-p", str(threads), "-c"]
    return ["gzip", "-c"]


def write_single(source, target, threads):
    with open(target, "wb") as out:
        awk = subprocess.Popen(["awk", BARE_PLUS, str(source)], stdout=subprocess.PIPE)
        compress = subprocess.run(compress_command(threads), stdin=awk.stdout, stdout=out)
        awk.stdout.close()
        return awk.wait() == 0 and compress.returncode == 0


def main(accession, fastq_dir, threads=1):
    fastq_dir = pathlib.Path(fastq_dir)
    threads = max(1, int(threads))
    work = fastq_dir / (accession + ".sra_tmp")
    target = fastq_dir / (accession + ".fastq.gz")
    partial = fastq_dir / (accession + ".fastq.gz.partial")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    reads = fetch(accession, work, threads)
    if len(reads) == 2:
        written = subprocess.run(["bash", str(CONCAT_MATES), str(reads[0]), str(reads[1]),
                                  str(partial), str(threads)]).returncode == 0
    else:
        written = write_single(reads[0], partial, threads)
    if not written:
        partial.unlink(missing_ok=True)
        fail(accession, "could not write {}".format(target))

    os.replace(partial, target)
    shutil.rmtree(work)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(*sys.argv[1:])
