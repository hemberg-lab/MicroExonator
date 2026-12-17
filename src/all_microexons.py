"""List every quantified microexon, for delta_microexons : all.

Usage: all_microexons.py Round2/TOTAL.ME_centric.txt > Report/out.all_quantified.txt
Adds the column names of out.robustly_detected.txt to the ME-centric table, so
both lists can be given to me_delta.py --microexons. No filter is applied.
"""

import csv
import sys

from robustness_filter import ROBUST_OUTPUT_COLUMNS

csv.field_size_limit(100000000)


def main(me_centric_file, out):
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(ROBUST_OUTPUT_COLUMNS)
    with open(me_centric_file) as source:
        for row in csv.reader(source, delimiter="\t"):
            if len(row) != len(ROBUST_OUTPUT_COLUMNS):
                sys.exit("{}: expected {} columns, found {}".format(
                    me_centric_file, len(ROBUST_OUTPUT_COLUMNS), len(row)))
            writer.writerow(row)


if __name__ == "__main__":
    main(sys.argv[1], sys.stdout)
