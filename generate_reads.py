import math , random
import numpy as np
from Bio import SeqIO


def read_generator(dna_string, read_length) :
    dna_length = len(dna_string)
    start = random.randint(0, dna_length - 1)
    if (start + read_length) <= dna_length :
        read = dna_string[start : start + read_length]
    else :
        overflow = start + read_length - dna_length
        read = dna_string[start : dna_length] + dna_string[ : overflow]
    return read , start


def fixedlength_reads_generator(dna_strings , labels , read_length , sequencing_coverage ) :

    read_sequences = []
    chromosome_label = []
    start_position = []
    for dna_string , label in zip(dna_strings , labels) :
        dna_length = len(dna_string)
        num_reads = math.ceil((sequencing_coverage * dna_length)/read_length)

        for _ in range(0,num_reads) :
            read , start_pos = read_generator(dna_string , read_length)
            read_sequences.append(read)
            chromosome_label.append(label)
            start_position.append(start_pos)

    return read_sequences , chromosome_label , start_position




def variablelength_reads_generator(
    dna_strings,
    labels,
    read_lengths,
    probabilities,
    sequencing_coverage,
):

    read_sequences = []
    chromosome_label = []
    start_position = []

    mean_read_length = np.average(read_lengths, weights=probabilities)

    for dna_string, label in zip(dna_strings, labels):

        dna_length = len(dna_string)

        num_reads = math.ceil(
            (sequencing_coverage * dna_length) / mean_read_length
        )

        for _ in range(num_reads):

            while True:
              read_length = np.random.choice(
                  read_lengths,
                  p=probabilities
              )
              if read_length >= 1000:
                  break

            # Read length cannot exceed genome length
            read_length = min(read_length, dna_length)

            read, start_pos = read_generator(
                dna_string,
                int(read_length)
            )

            read_sequences.append(read)
            chromosome_label.append(label)
            start_position.append(start_pos)

    return read_sequences, chromosome_label, start_position


def generate_from_nanopore_simplex(file_path) :
    read_lengths = []
    num_reads = []

    with open(file_path, "r") as f:
        for line in f:
            if line.strip():
                length, count = map(int, line.split())
                read_lengths.append(length)
                num_reads.append(count)
    return read_lengths,num_reads


if __name__ == "__main__" :
    dna_path = "/home/jahar/data/GCF_000006945.2_ASM694v2_genomic.fna"
    chromosomal_dna1 = plasmid1 = None

    for record in SeqIO.parse(dna_path, "fasta"):
        if ("plasmid" in record.description.lower()) :
            plasmid1 = str(record.seq)
        else :
            chromosomal_dna1 = str(record.seq)
    ##############################################################################
    # Generating from Nanopore Simplex Distribution    

    read_lengths , num_reads = generate_from_nanopore_simplex("/home/jahar/data/nanopore_simplex.txt")
    summ = sum(num_reads)
    probabilities = [ i/summ for i in num_reads]

    read_lengths = np.array(read_lengths)
    probabilities = np.array(probabilities)


    reads , chromosome_information , start_positions = variablelength_reads_generator(
    dna_strings = (chromosomal_dna1,plasmid1) ,
    labels=("chromosomal_dna1", "plasmid1") ,
    read_lengths=read_lengths,
    probabilities=probabilities,
    sequencing_coverage=30
    )

    #############################################################################


    # reads , chromosome_information , start_positions = fixedlength_reads_generator(dna_strings = (chromosomal_dna1,plasmid1) , 
    #                                                                                 labels=("chromosomal_dna1", "plasmid1") , 
    #                                                                                 read_length = 10000 , 
    #                                                                                 sequencing_coverage = 10)



    with open("/home/jahar/data/reads.txt", "w") as f:
        for read in reads:
            f.write(read + "\n")


    with open("/home/jahar/data/labels.txt", "w") as f:
        for label in chromosome_information:
            f.write(label + "\n")

