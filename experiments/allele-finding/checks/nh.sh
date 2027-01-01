#!/bin/bash
# one V naive accuracy job (naive_hamming.py) on an NFS host: nh.sh <run dir> <replay dir> <method>
source $HOME/work/loris-experiments/exploris/.venv/bin/activate
export TERM=xterm LD_LIBRARY_PATH=/app/software/Mamba/23.11.0-0/lib OMP_NUM_THREADS=1
python /fh/fast/matsen_e/dralph/partis-germline-inference/q/naive_hamming.py "$@" || echo "nh FAILED $* $(hostname)"
