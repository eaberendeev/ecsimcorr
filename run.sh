#!/usr/bin/env bash
#$ -S /bin/bash
#$ -V
#$ -cwd
#$ -q  plasma@en067.binp.gcf
#$ -pe smp 256
#$ -j y
#$ -l h_rt=999:01:00
set -euo pipefail

unset np

python3 build.py "$@"

# --tests builds/runs tests only; build.py returns before creating workdir.tmp.
for arg in "$@"; do
    if [[ "$arg" == --tests || "$arg" == --help || "$arg" == -h ]]; then
        exit 0
    fi
done

WORKDIR_FILE="workdir.tmp"

if [ ! -f "$WORKDIR_FILE" ]; then
    echo "Missing $WORKDIR_FILE" >&2
    exit 1
fi

# Read first line = workdir path, second line = NumProcs
RUN_DIR=$(sed -n '1p' "$WORKDIR_FILE")
np=$(sed -n '2p' "$WORKDIR_FILE" | tr -d '[:space:]')

rm -f workdir.tmp

if [ -z "$RUN_DIR" ]; then
    echo "Empty $WORKDIR_FILE" >&2
    exit 1
fi

if [ ! -x "$RUN_DIR/beren3d" ]; then
    echo "Missing executable $RUN_DIR/beren3d" >&2
    exit 1
fi

cd "$RUN_DIR"
echo "Running in $RUN_DIR with $np threads"
OMP_NUM_THREADS=$np OMP_PLACES=cores OMP_PROC_BIND=true numactl --interleave=all ./beren3d
