"""Keep the discovered microexons found in enough FASTQ files.

A microexon counts as found in a file when at least one of the file's reads
passes the discovery filters for it, on any of its host junctions. The two
files of a paired-end sample count separately; SRA runs are a single file.

The full table stays in Round1/TOTAL/. Annotated and ME_DB microexons dropped
here are still quantified: Get_ME_from_annotation adds those that are missing
from the discovered list.

Usage: recurrent_microexons.py TOTAL.sam.row_ME.filter1.ME_centric MIN_FILES
       sample.sam.row_ME.filter1 [...] > table
"""

import sys
from collections import defaultdict


def files_by_insertion(filter1_files):
    """{(junction, inserted sequence): set of file numbers}"""

    files = defaultdict(set)
    for number, path in enumerate(filter1_files):
        with open(path) as handle:
            for line in handle:
                row = line.split()
                if len(row) == 16:  # as Micro_Exon_table, which skips broken lines
                    files[(row[3].split("|")[0], row[9])].add(number)
    return files


def main(me_centric, min_files, filter1_files):
    min_files = int(min_files)
    files = files_by_insertion(filter1_files)
    total = kept = 0
    with open(me_centric) as handle:
        for line in handle:
            row = line.rstrip("\n").split("\t")
            found_in = set()
            for junction in row[3].split(","):
                found_in |= files.get((junction, row[6]), set())
            total += 1
            if len(found_in) >= min_files:
                kept += 1
                sys.stdout.write(line)
    print("{} of {} discovered microexons were found in at least {} files".format(kept, total, min_files), file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
