# CYCLOVER: A Bacterial Genome Assembly Framework Using Maximum Weight Cycle Covers on Read Overlap Graphs

This project implements a genome assembly pipeline based on the Maximum Weight Cycle Cover (MWCC) approach. The workflow consists of three main stages: read generation, overlap graph construction, and MWCC computation.

## Files

- `generate_reads.py` – Generates sequencing reads from the reference genome.
- `overlap_graph.cpp` – Constructs the read overlap graph for a specified minimum overlap threshold.
- `mwcc.py` – Computes the Maximum Weight Cycle Cover from the generated overlap graph.
- `reconstruct.py` - Reconstructs the DNA sequences from the identified cycles by following the read order and overlap relationships.
- `experiment.sh` – Executes the complete pipeline.
- `reconstruct_dna.sh` - Reconstructs the DNA from cycles. Note that this does not merge different cycles to form a single DNA sequence; it only reconstructs each cycle independently as a separate DNA sequence. 

## Workflow

1. Generate sequencing reads.
2. Compile the overlap graph construction program.
3. Build the overlap graph using the specified minimum overlap threshold.
4. Compute the Maximum Weight Cycle Cover.
5. Save the generated outputs and logs.

## Running the Pipeline

```bash
bash experiment.sh
```

## Minimum Overlap Threshold

The overlap threshold is controlled by the `MIN_OVERLAP` variable in `run.sh`. Modify this value to run experiments with different minimum overlap lengths.

## Outputs

The pipeline generates:

- Simulated sequencing reads
- Overlap graph
- Maximum Weight Cycle Cover results
- Execution logs (`output.log` and `error.log`)
