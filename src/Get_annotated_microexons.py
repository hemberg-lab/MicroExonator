import sys
import csv
from Bio import SeqIO
from Bio.Seq import Seq
import pybedtools
from pybedtools import BedTool
import pyBigWig
from collections import defaultdict

from host_introns import containing_junctions, drop_shared, introns_to_add, with_added_introns
from intron_hits import containing_introns
from tag_paths import maximal_flanks, path_label
from synthetic_skip_tags import (
    load_tag_introns,
    microexon_boundaries,
    needs_synthetic_tag,
    parse_microexon_id,
    skip_tag_record,
)



Genome = {}


def percent (c, total):
    try:
        return (100*float(c))/float(total)
    except ZeroDivisionError:
        return 0

def Genomictabulator(fasta):

    print("Loading genome into RAM memory ...", end=" ", file=sys.stderr)

    f = open(fasta)

    for chrfa in SeqIO.parse(f, "fasta"):
        Genome[chrfa.id] = chrfa.seq

    print("OK", file=sys.stderr)

    f.close()



def PWM_to_dict(file):
    reader = csv.reader(open(file), delimiter = '\t')
    header = next(reader)
    header_dict = {}
    col = 0

    matrix = {}

    for name in header:
        header_dict[name] = col
        col += 1

    A_frec = []
    C_frec = []
    G_frec = []
    T_frec = []
    N_freq = []

    for row in reader:
        A = row[header_dict["A"]]
        C = row[header_dict["C"]]
        G = row[header_dict["G"]]
        T = row[header_dict["T"]]

        A_frec.append(float(A))
        C_frec.append(float(C))
        G_frec.append(float(G))
        T_frec.append(float(T))
        N_freq.append(0)

    matrix["A"] = A_frec
    matrix["C"] = C_frec
    matrix["G"] = G_frec
    matrix["T"] = T_frec
    matrix["N"] = N_freq

    return matrix


def main(ME_centric, bed12, U2_GTAG_5_file, U2_GTAG_3_file, phylop, ME_len, ME_DB=False, existing_SJ_tags="NA", flank=100, discovered_out="NA"):


    # Tag flanks must be at least as long as the reads (max_read_len); reads
    # longer than a flank cannot align end to end across every junction.
    n = flank

    min_intron_lenght = 80


    if phylop!="NA":
        phylop_bw = pyBigWig.open(phylop)


    U2_GTAG_5 = PWM_to_dict(U2_GTAG_5_file)
    U2_GTAG_3 = PWM_to_dict(U2_GTAG_3_file)

    U2_GTAG_5_max_score = 0
    U2_GTAG_3_max_score = 0

    for index in range(13):
        U2_GTAG_5_max_score += max(U2_GTAG_5['A'][index], U2_GTAG_5['C'][index], U2_GTAG_5['T'][index], U2_GTAG_5['G'][index])

    for index in range(17):
        U2_GTAG_3_max_score += max(U2_GTAG_3['A'][index], U2_GTAG_3['C'][index], U2_GTAG_3['T'][index], U2_GTAG_3['G'][index])

    TOTAL_U2_max_score = U2_GTAG_5_max_score + U2_GTAG_3_max_score

    found_ME = set([])
    discovered = {}  # ME: row; repeated rows are kept once
    ME_chroms = set([])

    if ME_centric!="NA":

        for row in csv.reader(open(ME_centric), delimiter = '\t'):

            ME, transcript, sum_total_coverage, total_SJs, total_coverages, len_micro_exon_seq_found, micro_exon_seq_found, total_number_of_micro_exons_matches, U2_scores, mean_conservations, P_MEs, total_ME = row

            ME_strand, ME_start, ME_end = ME.split("_")[-3:]
            ME_chrom =  "_".join(ME.split("_")[:-3])

            found_ME.add(ME)
            discovered.setdefault(ME, row)
            ME_chroms.add(ME_chrom)

    introns = set([])
    non_detected_ME = defaultdict(list) # a microexon can be derived from more than one transcript. The idea is to collapese the transcript

    SJ_start_seqs = {}
    SJ_end_seqs = {}


    for row in csv.reader(open(bed12), delimiter = '\t'):


        blocksizes = list(map(int, row[10].strip(",").split(",")))
        qstarts = list(map(int, row[11].strip(",").split(",")))


        start = int(row[1])
        end = int(row[2])
        strand = row[5]
        bn = int(row[9])
        chrom = row[0]
        transcript = row[3]

        f_seq = ""
        r_seq= ""

        if chrom in Genome:



            for q1, q2, b1 in zip(qstarts, qstarts[1:], blocksizes):

                istart = start + q1 + b1
                iend = start + q2

                SJ_ID =  transcript + str(istart)


                intron = " ".join([chrom, str(istart), str(iend), "SJ", "0", strand])

                if istart < iend:

                    #if chrom in ME_chroms:

                    introns.add(intron)


                    # Indexing tag library


                    estart = start + q1
                    eend = start + q1 + b1

                    f_seq += str(Genome[chrom][estart:eend])


                    SJ_start_seqs.setdefault((chrom, eend), set()).add(f_seq[-flank:])




            for q1, b1 in zip(qstarts[::-1],  blocksizes[::-1]):

                estart = start + q1
                eend =  start + q1 + b1

                r_seq = str(Genome[chrom][estart:eend]) + r_seq


                SJ_end_seqs.setdefault((chrom, estart), set()).add(r_seq[:flank])






            for q1, q2, q3, b1, b2, b3 in zip(qstarts, qstarts[1:] , qstarts[2:], blocksizes, blocksizes[1:], blocksizes[2:]):

                estart = start + q2
                eend = start + q2 + b2
                elength = eend - estart
                exon = "_".join([chrom, strand, str(estart),  str(eend)])

                SJ_start = start + q1 + b1
                SJ_end = start + q3
                ME_intron = " ".join([chrom, str(SJ_start), str(SJ_end), "SJ", "0", strand])

                if SJ_start <SJ_end:



                    dn = Genome[chrom][(estart-2):estart] + Genome[chrom][eend:(eend+2)]

                    if strand=="-":
                        dn = dn.reverse_complement()

                    dn = str(dn).upper()



                    if elength <= ME_len and dn=="AGGT":

                        #if chrom in ME_chroms:

                        introns.add(ME_intron)

                        non_detected_ME[(chrom, estart, eend, strand, elength)].append(transcript)




    ##### Microexon database ######


    if ME_DB!=False:


        for row in csv.reader(open(ME_DB), delimiter = '\t'):


            if len(row)==12:


                blocksizes = list(map(int, row[10].strip(",").split(",")))
                qstarts = list(map(int, row[11].strip(",").split(",")))


                start = int(row[1])
                end = int(row[2])
                strand = row[5]
                bn = int(row[9])
                chrom = row[0]

                if chrom in Genome:


                    for q1, q2, q3, b1, b2, b3 in zip(qstarts, qstarts[1:] , qstarts[2:], blocksizes, blocksizes[1:], blocksizes[2:]):


                        estart = start + q2
                        eend = start + q2 + b2
                        elength = eend - estart
                        exon = "_".join([chrom, strand, str(estart), str(eend)])
                        transcript = row[3]

                        SJ_start = start + q1 + b1
                        SJ_end = start + q3
                        ME_intron = " ".join([chrom, str(SJ_start), str(SJ_end), "SJ", "0", strand])



                        dn = Genome[chrom][(estart-2):estart] + Genome[chrom][eend:(eend+2)]

                        if strand=="-":
                            dn = dn.reverse_complement()

                        dn = str(dn).upper()





                        if elength <= ME_len and dn=="AGGT" and exon not in found_ME:

                            #introns.add(ME_intron)

                            non_detected_ME[(chrom, estart, eend, strand, elength)].append(transcript)


            if len(row)==6:

                chrom, estart, eend, ID, score, strand = row
                estart = int(estart)
                eend = int(eend)
                elength = eend - estart
                exon = "_".join([chrom, strand, str(estart), str(eend)])

                if chrom in Genome:

                    dn = Genome[chrom][(estart-2):estart] + Genome[chrom][eend:(eend+2)]

                    if strand=="-":
                        dn = dn.reverse_complement()

                    dn = str(dn).upper()

                    if elength <= ME_len and dn=="AGGT" and exon not in found_ME:

                        non_detected_ME[(chrom, estart, eend, strand, elength)].append(ID)

            if len(row)==1:
                ME = row[0]
                chrom = "_".join(ME.split("_")[:-3])
                strand, estart, eend = ME.split("_")[-3:]

                estart = int(estart)
                eend = int(eend)
                db_len = eend-estart
                #print(row, chrom, estart, eend)
                if chrom in Genome:

                    dn = Genome[chrom][(estart-2):estart] + Genome[chrom][eend:(eend+2)]

                    if strand=="-":
                        dn = dn.reverse_complement()

                    #print(elength, ME_len, dn, ME, found_ME)

                    #if elength <= ME_len and dn=="AGGT" and exon not in found_ME: enabeling non-canonical annotated microexons
                    #if elength <= ME_len and ME not in found_ME:
                    non_detected_ME[(chrom, estart, eend, strand, db_len)].append(ME)

                else:
                    print(ME + "Chromosome not in genome")


    # One flank per distinct annotated path (see src/tag_paths.py)
    SJ_start_seqs = {k: maximal_flanks(v, "up") for k, v in SJ_start_seqs.items()}
    SJ_end_seqs = {k: maximal_flanks(v, "down") for k, v in SJ_end_seqs.items()}

    introns_str =  "\n".join(list(introns))


    intron_bed = BedTool(introns_str , from_string=True)
    intron_bed = intron_bed.sort()

    # Containing introns of every microexon, from one bedtools call (src/intron_hits.py)
    # Discovered microexons that are not annotated go through the same search.
    annotated_ME = {"_".join([c, st, str(s), str(e)]) for (c, s, e, st, l) in non_detected_ME}
    only_discovered = {}
    for ME in discovered:
        ME_chrom, ME_strand, ME_start, ME_end = parse_microexon_id(ME)
        if ME not in annotated_ME and ME_chrom in Genome:
            only_discovered[ME] = (ME_chrom, ME_start, ME_end, ME_strand, ME_end - ME_start)

    ME_introns = containing_introns(intron_bed, list(non_detected_ME) + list(only_discovered.values()))


    TOTAL_SJ_starts = set([])
    TOTAL_SJ_ends = set([])

    # Synthetic skipping tags (see src/synthetic_skip_tags.py): one per containing
    # intron that has no skipping tag and does not border another microexon.
    write_synthetic = existing_SJ_tags != "NA"
    existing_skip_introns = load_tag_introns(existing_SJ_tags) if write_synthetic else set()
    synthetic_written = set()
    ME_boundaries = microexon_boundaries(
        [(c, st, s, e) for (c, s, e, st, l) in non_detected_ME]
        + [parse_microexon_id(me) for me in found_ME]
    )
    annotated_SJs, annotated_seqs = {}, {}
    synthetic_out = open('data/ME_synthetic_skip_tags.txt', 'w')

    def write_tags(out_tags, SJ, ME, transcript, SJ_chrom, SJ_start, SJ_end, SJ_strand, estart, eend):
        """Inclusion tags of one microexon on one intron, and a skipping tag if it has none."""

        micro_exon_seq_found = Genome[SJ_chrom][estart:eend]
        if SJ_strand == "-":
            micro_exon_seq_found = micro_exon_seq_found.reverse_complement()
        micro_exon_seq_found = str(micro_exon_seq_found).upper()

        path_pairs = [
            (UP_TAG, DOWN_TAG)
            for UP_TAG in SJ_start_seqs[(SJ_chrom, int(SJ_start) )]
            for DOWN_TAG in SJ_end_seqs[(SJ_chrom, int(SJ_end) )]
        ]
        write_skip = write_synthetic and needs_synthetic_tag(
            SJ_chrom, SJ_strand, int(SJ_start), int(SJ_end),
            existing_skip_introns, synthetic_written, ME_boundaries,
        )

        for path_index, (UP_TAG, DOWN_TAG) in enumerate(path_pairs):

            path_transcript = path_label(transcript, path_index)

            ME_TAG = UP_TAG +  Genome[SJ_chrom][estart:eend] + DOWN_TAG

            tag_pos = "_".join(map(str, [len(UP_TAG), micro_exon_seq_found, len(DOWN_TAG)]))

            if SJ_strand == "-":

                 ME_TAG = ME_TAG.reverse_complement()

                 tag_pos = "_".join(map(str, [len(UP_TAG), micro_exon_seq_found, len(DOWN_TAG)][::-1]))

            ME_TAG = str(ME_TAG).upper()

            out_tags.write(">" + "|".join([ SJ, path_transcript ,  tag_pos]) + "\n" )
            out_tags.write(ME_TAG + "\n")

            if write_skip:
                skip_header, skip_sequence = skip_tag_record(
                    SJ_chrom, SJ_strand, int(SJ_start), int(SJ_end),
                    path_transcript, UP_TAG, DOWN_TAG,
                )
                out_tags.write(">" + skip_header + "\n")
                out_tags.write(skip_sequence + "\n")
                synthetic_out.write("\t".join([SJ, ME, path_transcript]) + "\n")

        if write_skip:
            synthetic_written.add(SJ)

    with open('data/ME_canonical_SJ_tags.DB.fa', 'w') as out_tags, open('data/DB.ME_centric', 'w') as out_ME_centric,  open('data/DB.ME_centric.non_overlaping.txt', 'w') as  non_overlaping_out  :

        for i in non_detected_ME.items():

            ME_info, transcripts = i

            chrom, estart, eend, strand, elength = ME_info

            transcript = transcripts[0]

            #ME = "_".join([chrom, str(estart), strand, str(eend)])
            ME = "_".join([chrom, strand, str(estart),  str(eend)])

            up_exon_dn = Genome[chrom][(estart-2):estart]
            down_exon_dn = Genome[chrom][eend:(eend+2)]

            if strand=="-":
                up_exon_dn = up_exon_dn.reverse_complement()
                down_exon_dn = down_exon_dn.reverse_complement()

            up_exon_dn = str(up_exon_dn).upper()
            down_exon_dn = str(down_exon_dn).upper()


                        #if  ME=="chr6_+_36205401_36205420":
                        #    print("chr6_+_36205401_36205420", elength, ME)


            #if elength <= ME_len  and ME not in found_ME:


                                #if ME=="chr6_+_36205401_36205420":
                                #    print("chr6_+_36205401_36205420")

            if phylop=="NA":

                mean_conservation=0

            else:

                try:
                    mean_conservation= phylop_bw.stats(chrom, estart-2, eend+2, type="mean")[0]
                except RuntimeError:
                    mean_conservation=0

                if mean_conservation==None:
                    mean_conservation=0


            ME5 = str(Genome[chrom][estart-14:estart+3]).upper()
            ME3 = str(Genome[chrom][eend-3:eend+10]).upper()

            micro_exon_seq_found = str(Genome[chrom][estart:eend]).upper()


            if strand == "-":

                ME5 = str(Genome[chrom][eend-3:eend+14].reverse_complement()).upper()
                ME3 = str(Genome[chrom][estart-10:estart+3].reverse_complement()).upper()

                micro_exon_seq_found = str(Genome[chrom][estart:eend].reverse_complement()).upper()



            U2_score = 0

            i = 0

            for N in ME5:
                U2_score += U2_GTAG_3[N][i]
                i += 1

            i = 0

            for N in ME3:
                U2_score += U2_GTAG_5[N][i]
                i += 1

            U2_score = percent(U2_score, TOTAL_U2_max_score)



            SJs_bed = ME_introns.get(ME_info, [])


            SJs = set([])

            SJ_starts = []
            SJ_ends = []

            if len(SJs_bed)==0:
                non_overlaping_out.write("\t".join(map(str, ME_info)) + "\n")


            if len(SJs_bed)!=0:


                for sj in SJs_bed:

                    SJ_chrom, SJ_start, SJ_end, ID, score, SJ_strand = str(sj).strip("\n").split("\t")
                    SJ = SJ_chrom + ":" + SJ_start + SJ_strand + SJ_end

                    SJ_starts.append(int(SJ_start))
                    SJ_ends.append(int(SJ_end))

                    SJs.add(SJ)

                    TOTAL_SJ_starts.add((chrom, SJ_start))
                    TOTAL_SJ_ends.add((chrom, SJ_end))


                    ### TAG creation


                    write_tags(out_tags, SJ, ME, transcript, SJ_chrom, SJ_start, SJ_end, SJ_strand, estart, eend)

                    # print ">" + "|".join([ ME_TAG_ID, transcript,  tag_pos ])
                    # print ME_TAG





                total_SJs = ",".join(SJs)
                annotated_SJs[ME] = SJs
                annotated_seqs[ME] = micro_exon_seq_found



                min_intron_seq = str(Genome[chrom][max(SJ_starts):min(SJ_ends)]).upper()

                if strand == "-":

                    min_intron_seq = str(Genome[chrom][max(SJ_starts):min(SJ_ends)].reverse_complement()).upper()



                total_number_of_micro_exons_matches = min_intron_seq.count(up_exon_dn + micro_exon_seq_found + down_exon_dn)


                P_ME =  1 - ( 1 - (float(1)/float(4**len(micro_exon_seq_found)+4)))**( len(min_intron_seq) - (len(micro_exon_seq_found)+4))


                info = ME, transcript, 0, total_SJs, 0, elength, micro_exon_seq_found, total_number_of_micro_exons_matches, U2_score, mean_conservation, P_ME, "|".join(map(str,  [ME, U2_score, mean_conservation]))


                out_ME_centric.write("\t".join(map(str, info)) + "\n")

        if discovered_out != "NA":

            additions = {
                ME: introns_to_add(info[1], info[2], set(discovered[ME][3].split(",")), ME_introns.get(info, []))
                for ME, info in only_discovered.items()
            }
            listed = {ME: discovered[ME][3].split(",") for ME in only_discovered}
            sequences = {ME: discovered[ME][6] for ME in only_discovered}
            listed.update(annotated_SJs)
            sequences.update(annotated_seqs)
            additions = drop_shared(additions, sequences, listed)

            with open(discovered_out, 'w') as out_discovered:

                for ME, row in discovered.items():

                    if ME in only_discovered:

                        chrom, estart, eend, strand, elength = only_discovered[ME]
                        added = additions[ME]

                        # Every flank path of the listed junctions too: the Round1 tags they
                        # were found on leave out paths through short exons, such as a
                        # neighbouring microexon.
                        listed_introns = [(SJ, line) for SJ, line in containing_junctions(ME_introns.get(only_discovered[ME], [])).items()
                                          if SJ in listed[ME]]

                        for SJ, line in listed_introns + added:
                            SJ_chrom, SJ_start, SJ_end, ID, score, SJ_strand = line.split("\t")
                            write_tags(out_tags, SJ, ME, row[1], SJ_chrom, SJ_start, SJ_end, SJ_strand, estart, eend)

                        if added:
                            row = with_added_introns(row, [SJ for SJ, line in added])

                    out_discovered.write("\t".join(row) + "\n")

    synthetic_out.close()




#           else:
#               non_overlaping_out.write("\t".join(map(str, ME_info)) + "\n")







#ME, transcript, sum_total_coverage, total_SJs, total_coverages, len_micro_exon_seq_found, micro_exon_seq_found, total_number_of_micro_exons_matches, U2_scores, mean_conservations, P_MEs, total_ME = row


if __name__ == '__main__':
    Genomictabulator(sys.argv[1])
    existing_SJ_tags = sys.argv[9] if len(sys.argv) > 9 else "NA"
    flank = int(sys.argv[10]) if len(sys.argv) > 10 else 100
    discovered_out = sys.argv[11] if len(sys.argv) > 11 else "NA"
    main (sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6], int(sys.argv[7]), sys.argv[8], existing_SJ_tags, flank, discovered_out)


#python3 ~/my_src/Micro-Exonator/Get_annotated_microexons.py ../../../../../Genome/mm10/mm10.fa Round1/TOTAL/TOTAL.sam.row_ME.filter1.ME_centric ../../../../../Genome/mm10/Tracks/Gene_annotation/gencode.vM11.annotation.bed12 ../../../../../Genome/mm10/Tracks/SpliceRack/mm10_GT_AG_U2_5.good.matrix ../../../../../Genome/mm10/Tracks/SpliceRack/mm10_GT_AG_U2_3.good.matrix ../../../../../Genome/mm10/Tracks/Phylop/mm10.60way.phyloP60way.bw 30
