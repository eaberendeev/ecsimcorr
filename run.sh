### parameters for start in queue. Not used for loca run
#!/usr/bin/env bash
#$ -S /bin/bash
#$ -V
#$ -cwd
#$ -q  plasma@en067.binp.gcf
##$ -pe mpi 1
#$ -pe smp 256
#$ -j y
#$ -l h_rt=999:01:00
set -euo pipefail

unset np

python3 build.py "$@"

# --tests builds/runs tests only; build.py returns before creating workdir.tmp.
for arg in "$@"; do
    if [ "$arg" = "--tests" ]; then
        exit 0
    fi
done

WORKDIR_FILE="workdir.tmp"

if [ ! -f "$WORKDIR_FILE" ]; then
    echo "Ошибка: файл $WORKDIR_FILE не найден" >&2
    exit 1
fi

# Read first line = workdir path, second line = NumProcs
RUN_DIR=$(sed -n '1p' "$WORKDIR_FILE" | tr -d '[:space:]')
np=$(sed -n '2p' "$WORKDIR_FILE" | tr -d '[:space:]')

rm -f workdir.tmp 

if [ -z "$RUN_DIR" ]; then
    echo "Ошибка: файл $WORKDIR_FILE пуст" >&2
    rm -f "$WORKDIR_FILE"
    exit 1
fi


if [ ! -x "$RUN_DIR/beren3d" ]; then
    echo "Ошибка: исполняемый файл не найден в $RUN_DIR" >&2
    exit 1
fi

cd "$RUN_DIR"
MPI_RANKS="${MPI_RANKS:-1}"
HAS_MPI=0
if ldd ./beren3d 2>/dev/null | grep -qE 'libmpi|libmpich' || nm -D ./beren3d 2>/dev/null | grep -q 'MPI_Init'; then
    HAS_MPI=1
fi

if [ "$HAS_MPI" -eq 1 ]; then
    if [ "$MPI_RANKS" -gt "$np" ]; then
        echo "Ошибка: MPI_RANKS ($MPI_RANKS) больше числа потоков np ($np)" >&2
        exit 1
    fi
    OMP_THREADS=$((np / MPI_RANKS))
    if [ $((np % MPI_RANKS)) -ne 0 ]; then
        echo "Предупреждение: np ($np) не делится на MPI_RANKS ($MPI_RANKS); использую $OMP_THREADS потоков на ранг" >&2
    fi
    echo "Running in $RUN_DIR with $MPI_RANKS MPI ranks x $OMP_THREADS OpenMP threads"
    OMP_NUM_THREADS="$OMP_THREADS" OMP_PLACES=cores OMP_PROC_BIND=true mpirun -np "$MPI_RANKS" ./beren3d
else
    if [ "$MPI_RANKS" -gt 1 ]; then
        echo "Ошибка: ./beren3d собран без MPI, запуск с MPI_RANKS=$MPI_RANKS невозможен" >&2
        exit 1
    fi
    echo "Running in $RUN_DIR with $np OpenMP threads (no MPI)"
    OMP_NUM_THREADS="$np" OMP_PLACES=cores OMP_PROC_BIND=true ./beren3d
fi
