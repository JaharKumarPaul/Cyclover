def load_reads(file_path):
    """
    Reads reads.txt.
    Assumes one DNA read per line.
    """

    reads = []

    with open(file_path, "r") as f:
        for line in f:
            line = line.strip()

            if line:
                reads.append(line)

    return reads


def load_overlap_graph(file_path):

    overlap_dict = {}

    with open(file_path, "r") as f:

        for line in f:

            tokens = list(map(int, line.split()))

            u = tokens[0]

            i = 1

            while i < len(tokens):

                v = tokens[i]
                overlap = tokens[i + 1]

                overlap_dict[(u, v)] = overlap

                i += 2

    return overlap_dict


def reconstruct_cycle(cycle, reads, overlap_dict):

    if not cycle:
        return ""

    assembly = reads[cycle[0]]

    for i in range(1, len(cycle)):

        u = cycle[i - 1]
        v = cycle[i]

        if (u, v) not in overlap_dict:

            raise ValueError(
                f"Overlap not found for {u} -> {v}"
            )

        overlap = overlap_dict[(u, v)]

        assembly += reads[v][overlap:]

    return assembly


def save_fasta(file_path, cycle_number, sequence):

    with open(file_path, "w") as f:

        f.write(f">cycle_{cycle_number}\n")

        for i in range(0, len(sequence), 80):
            f.write(sequence[i:i + 80] + "\n")



if __name__ == "__main__":

    reads_file = "/home/jahar/data/reads.txt"

    adjacency_file = "/home/jahar/data/adjacency_list.txt"


    reads = load_reads(reads_file)

    print("Number of reads:", len(reads))

    overlap_dict = load_overlap_graph(
        adjacency_file
    )

    print("Number of overlap edges:", len(overlap_dict))

    cycles = []

    with open("/home/jahar/data/cycles.txt") as f:
        for line in f:
            parts = line.strip().split(": ", 1)

            if len(parts) == 2:
                cycle = list(map(int, parts[1].split()))
                cycles.append(cycle)


    for i, cycle in enumerate(cycles):

        print()
        print("--------------------------------------")
        print(f"Cycle {i + 1}")
        print("--------------------------------------")

        print("Number of reads:", len(cycle))

        assembly = reconstruct_cycle(
            cycle,
            reads,
            overlap_dict
        )

        print(
            "Assembled length:",
            len(assembly)
        )

        last_read = cycle[-1]
        first_read = cycle[0]

        if (last_read, first_read) in overlap_dict:

            closing_overlap = overlap_dict[
                (last_read, first_read)
            ]

            print(
                "Closing overlap:",
                closing_overlap
            )

        else:

            print(
                "WARNING: closing edge not found"
            )

        output_file = (
            f"/home/jahar/data/"
            f"cycle_{i + 1}.fasta"
        )

        save_fasta(
            output_file,
            i + 1,
            assembly
        )

        print(
            "Saved:",
            output_file
        )
