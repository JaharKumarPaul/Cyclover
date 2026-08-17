#!/bin/bash

# -----------------------------------------------
# Job Configuration (replace placeholders as needed)
# -----------------------------------------------
#PBS -N <JOB_NAME>
#PBS -l nodes=1:ppn=<NUM_THREADS>
#PBS -q <QUEUE_NAME>
#PBS -l walltime=<HH:MM:SS>
#PBS -o output.log
#PBS -e error.log

echo "========== Job Started =========="
date

cd "$PBS_O_WORKDIR"

echo "Working Directory: $(pwd)"

# -----------------------------------------------
# Load required environment (replace as needed)
# -----------------------------------------------
module load <COMPILER_MODULE>
module load <PYTHON_MODULE>

echo "Python:"
which python3
python3 --version

echo "Compiler:"
which g++
g++ --version

# -----------------------------------------------
# Generate reads
# -----------------------------------------------
echo
echo "========== Generating Reads =========="
python3 ./generate_reads.py

# -----------------------------------------------
# Compile overlap graph program
# -----------------------------------------------
echo
echo "========== Compiling Overlap Graph =========="

g++ -O3 -march=native -fopenmp \
    ./overlap_graph.cpp \
    -o overlap_graph

if [ $? -ne 0 ]; then
    echo "Compilation failed!"
    exit 1
fi

# -----------------------------------------------
# Parallel settings
# -----------------------------------------------
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-<NUM_THREADS>}
echo "OMP_NUM_THREADS=$OMP_NUM_THREADS"

# -----------------------------------------------
# Run for different overlap thresholds
# -----------------------------------------------
for MIN_OVERLAP in <MIN_OVERLAP>
do
    echo
    echo "==============================================="
    echo "Running with MIN_OVERLAP = $MIN_OVERLAP"
    echo "==============================================="
    date

    # Build overlap graph
    ./overlap_graph "$MIN_OVERLAP"

    if [ $? -ne 0 ]; then
        echo "Overlap graph construction failed for overlap $MIN_OVERLAP"
        exit 1
    fi

    # Run MWCC
    python3 ./mwcc.py "$MIN_OVERLAP"

    if [ $? -ne 0 ]; then
        echo "MWCC failed for overlap $MIN_OVERLAP"
        exit 1
    fi

    echo "Finished overlap = $MIN_OVERLAP"
    date
done

echo
echo "========== All Experiments Finished =========="
date
