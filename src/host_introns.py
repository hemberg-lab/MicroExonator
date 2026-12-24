"""Host introns of discovered microexons.

Discovery (Round1) lists a microexon only with the junctions whose reads
contained it. Reads from its other host introns were then not counted, and PSI
could be wrong. Discovered microexons are therefore quantified on every
annotated intron that contains them, as annotated and ME_DB microexons are.
"""


def containing_junctions(containing):
    """{junction ID: BED6 line}, in order of position."""
    lines = {}
    for line in sorted(containing, key=lambda l: tuple(map(int, l.split("\t")[1:3]))):
        chrom, start, end, _, _, strand = line.split("\t")
        lines["{}:{}{}{}".format(chrom, start, strand, end)] = line
    return lines


def introns_to_add(start, end, listed, containing):
    """Containing introns to add to a discovered microexon, sorted.

    start, end: microexon coordinates (0-based, end exclusive).
    listed: junction IDs the microexon already has.
    containing: BED6 lines from intron_hits.containing_introns.
    As in the discovery search (row_ME2.py), the intron must also contain the
    AG and GT next to the microexon.
    """
    added = []
    for junction, line in containing_junctions(containing).items():
        intron_start, intron_end = map(int, line.split("\t")[1:3])
        if junction not in listed and intron_start + 2 <= start and end + 2 <= intron_end:
            added.append((junction, line))
    return added


def drop_shared(additions, sequences, listed):
    """Leave out added introns whose reads could belong to two microexons.

    additions: {microexon: [(junction, BED6 line), ...]} from introns_to_add.
    sequences: {microexon: sequence}, also for the microexons in `listed`.
    listed: {microexon: junctions it already has}.
    Two microexons with the same sequence in the same intron give the same
    inclusion tag, so its reads would be counted for both.
    """
    users = {}
    for microexon, junctions in listed.items():
        for junction in junctions:
            users.setdefault((junction, sequences[microexon]), set()).add(microexon)
    for microexon, added in additions.items():
        for junction, _ in added:
            users.setdefault((junction, sequences[microexon]), set()).add(microexon)
    return {
        microexon: [a for a in added if len(users[a[0], sequences[microexon]]) == 1]
        for microexon, added in additions.items()
    }


def with_added_introns(row, junctions):
    """ME_centric row with extra junctions, which have no discovery reads."""
    row = list(row)
    row[3] = ",".join([row[3]] + junctions)
    row[4] = ",".join([row[4]] + ["0"] * len(junctions))
    return row
