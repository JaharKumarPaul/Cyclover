#!/bin/bash

#PBS -N RECONSTRUCT
#PBS -l nodes=1:ppn=1
#PBS -q regular
#PBS -l walltime=01:00:00
#PBS -o reconstruct_output.log
#PBS -e reconstruct_error.log

echo "========== Reconstruction Started =========="
date

cd "$PBS_O_WORKDIR"

echo "Hostname: $(hostname)"
echo "Working Directory: $(pwd)"

# -------------------------------------------------
# Load Python
# -------------------------------------------------
module load python-3.9

echo "Python:"
which python3
python3 --version

# -------------------------------------------------
# Run reconstruction
# -------------------------------------------------
echo
echo "========== Reconstructing DNA =========="

python3 /home/jahar/src/reconstruct.py

if [ $? -ne 0 ]; then
    echo "Reconstruction failed!"
    exit 1
fi

echo
echo "========== Reconstruction Finished =========="
date
