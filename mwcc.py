from collections import Counter
import matplotlib.pyplot as plt
def construct_adjacency_list(file_path) :
    adjacency_list = []

    with open(file_path, "r") as f:
        for line in f:
            tokens = list(map(int, line.split()))

            edges = []

            i = 1

            while i < len(tokens):
                v = tokens[i]
                w = tokens[i + 1]
                edges.append((v, w))
                i += 2

            adjacency_list.append(edges)
    return adjacency_list


def graph_information(adjacency_list) :
    total_overlap = 0
    num_edges = 0

    max_overlap = 0
    best_edge = None

    for u, neighbours in enumerate(adjacency_list):
        for v, overlap in neighbours:

            total_overlap += overlap
            num_edges += 1

            if overlap > max_overlap:
                max_overlap = overlap
                best_edge = (u, v)

    average_overlap = total_overlap / num_edges if num_edges > 0 else 0
    out_degrees = [len(neighbours) for neighbours in adjacency_list]

    num_sinks = sum(d == 0 for d in out_degrees)
    avg_out_degree = sum(out_degrees) / len(out_degrees)
    max_out_degree = max(out_degrees)

    print(f"Number of edges      : {num_edges}")
    print(f"Maximum overlap      : {max_overlap}")
    # print(f"Average overlap      : {average_overlap:.2f}")
    print(f"Best edge            : {best_edge}")

    print("Sinks:", num_sinks)
    print("Average out-degree:", avg_out_degree)
    print("Maximum out-degree:", max_out_degree)
    print("Sink percentage:",
        100 * num_sinks / len(adjacency_list), "%")





def apply_min_overlap(edges, min_overlap):
    """
    Returns a new edge list where edges with
    overlap < min_overlap have weight 0.
    """

    new_edges = []

    for overlap, u, v in edges:
        if overlap < min_overlap:
            new_edges.append((0, u, v))
        else:
            new_edges.append((overlap, u, v))

    return new_edges




def mgreedy_cycle_cover(n, edges, read_chromosomes=None):

    edges.sort(reverse=True)

    succ = [-1] * n
    pred = [-1] * n

    parent = list(range(n))
    cycle_weight = [0] * n

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    cycles = []
    cycle_weights = []

    cycle_chromosome_counts = []

    for ov, u, v in edges:

        if succ[u] != -1 or pred[v] != -1:
            continue

        ru = find(u)
        rv = find(v)

        if ru == rv:

            succ[u] = v
            pred[v] = u

            total_weight = cycle_weight[ru] + ov

            cycle = [u]
            x = v

            while x != u:
                cycle.append(x)
                x = succ[x]

            cycles.append(cycle)
            cycle_weights.append(total_weight)

            if read_chromosomes is not None:
                chromosome_counts = Counter(
                    read_chromosomes[r] for r in cycle
                )
                cycle_chromosome_counts.append(chromosome_counts)

            continue

        succ[u] = v
        pred[v] = u

        parent[ru] = rv 
        cycle_weight[rv] += cycle_weight[ru] + ov


    return (
        succ,
        pred,
        cycles,
        cycle_weights,
        cycle_chromosome_counts
    )

def extract_edges(adjacency_list):
    edges = []

    for u, neighbours in enumerate(adjacency_list):
        for v, overlap in neighbours:
            edges.append((overlap, u, v))

    return edges



if __name__ == "__main__" :
    with open("/home/jahar/data/labels.txt") as f:
        chromosome_information = [line.strip() for line in f]

    adjacency_list  = construct_adjacency_list("/home/jahar/data/adjacency_list.txt")
    graph_information(adjacency_list)
    edges = extract_edges(adjacency_list)
    
    with open("/home/jahar/data/labels.txt") as f:
        chromosome_information = [line.strip() for line in f]

    succ, pred, cycles, cycle_weights, cycle_chromosome_counts = mgreedy_cycle_cover(
        n=len(chromosome_information),
        edges=edges,
        read_chromosomes=chromosome_information
    )
    print()
    print(f"Length of the cycle is {len(cycles)}")
    print(sum(cycle_weights)/(4857450 + 93933))
    print(cycle_chromosome_counts)




    # plt.figure(figsize=(8,5))
    # plt.plot(min_overlap_range_list, num_cycles, marker='o', linewidth=2)
    # plt.xlabel("Minimum Overlap Length")
    # plt.ylabel("Number of Cycles")
    # plt.title("Number of Cycles vs Minimum Overlap Length")
    # plt.xticks(min_overlap_range_list)
    # plt.grid(True)

    # plt.savefig("/home/jahar/plots/num_cycles_vs_min_overlap.png", dpi=300, bbox_inches="tight")
    # plt.close()

    # plt.figure(figsize=(8,5))
    # plt.plot(min_overlap_range_list, sanity_check_list, marker='o', linewidth=2)
    # plt.xlabel("Minimum Overlap Length")
    # plt.ylabel("Sum of Cycle Weights / Genome Length")
    # plt.title("Coverage Estimate vs Minimum Overlap Length")
    # plt.xticks(min_overlap_range_list)      
    # plt.grid(True)

    # plt.savefig("/home/jahar/plots/coverage_vs_min_overlap.png", dpi=300, bbox_inches="tight")
    # plt.close()








