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
    TOTAL_THREADS=$((MPI_RANKS * OMP_THREADS))

    # Detect local node topology so each MPI rank gets disjoint cores/hwthreads
    # and OpenMP threads stay inside their rank's cpuset.
    LOGICAL_CPUS=$(nproc 2>/dev/null || echo "$TOTAL_THREADS")
    PHYS_CORES="$LOGICAL_CPUS"
    NUMA_NODES=1
    if command -v lscpu >/dev/null 2>&1; then
        DETECTED_CORES=$(lscpu -p=CORE,SOCKET 2>/dev/null | grep -v '^#' | sort -u | wc -l | tr -d '[:space:]')
        DETECTED_NUMA=$(lscpu -p=NODE 2>/dev/null | grep -v '^#' | awk 'NF' | sort -u | wc -l | tr -d '[:space:]')
        if [[ "${DETECTED_CORES:-}" =~ ^[0-9]+$ ]] && [ "$DETECTED_CORES" -gt 0 ]; then
            PHYS_CORES="$DETECTED_CORES"
        fi
        if [[ "${DETECTED_NUMA:-}" =~ ^[0-9]+$ ]] && [ "$DETECTED_NUMA" -gt 0 ]; then
            NUMA_NODES="$DETECTED_NUMA"
        fi
    fi
    CORES_PER_NUMA=$((PHYS_CORES / NUMA_NODES))
    if [ "$CORES_PER_NUMA" -lt 1 ]; then
        CORES_PER_NUMA=1
    fi

    OMP_PLACES_VAL="${OMP_PLACES:-cores}"
    if [ -z "${OMP_PLACES+x}" ] && [ "$TOTAL_THREADS" -gt "$PHYS_CORES" ]; then
        OMP_PLACES_VAL="threads"
    fi
    OMP_PROC_BIND_VAL="${OMP_PROC_BIND:-close}"

    MPI_ARGS=()
    if [ -n "${MPI_BIND_ARGS+x}" ]; then
        if [ -n "$MPI_BIND_ARGS" ]; then
            read -r -a MPI_ARGS <<< "$MPI_BIND_ARGS"
        fi
    else
        MPIRUN_VER=$(mpirun --version 2>&1 || true)
        if grep -qi 'Open MPI' <<< "$MPIRUN_VER"; then
            # Open MPI binds np<=2 to a single core by default, throttling OpenMP to 1 core (2 HT threads).
            if [ "$MPI_RANKS" -eq 1 ]; then
                MPI_ARGS=(--bind-to none)
            elif [ "$TOTAL_THREADS" -le "$PHYS_CORES" ]; then
                if [ "$OMP_THREADS" -le "$CORES_PER_NUMA" ]; then
                    MPI_ARGS=(--map-by "numa:PE=${OMP_THREADS}" --bind-to core)
                else
                    MPI_ARGS=(--map-by "slot:PE=${OMP_THREADS}" --bind-to core)
                fi
            elif [ "$TOTAL_THREADS" -le "$LOGICAL_CPUS" ]; then
                MPI_ARGS=(--use-hwthread-cpus --map-by "slot:PE=${OMP_THREADS}" --bind-to hwthread)
            else
                MPI_ARGS=(--oversubscribe --bind-to none)
            fi
        elif grep -qiE 'HYDRA|MPICH|Intel\(R\) MPI' <<< "$MPIRUN_VER"; then
            # Hydra defaults to -bind-to none, which makes OMP_PROC_BIND pin every rank onto the same first cores.
            if [ "$MPI_RANKS" -eq 1 ]; then
                MPI_ARGS=(-bind-to none)
            elif [ "$TOTAL_THREADS" -le "$PHYS_CORES" ]; then
                MPI_ARGS=(-bind-to "core:${OMP_THREADS}")
            elif [ "$TOTAL_THREADS" -le "$LOGICAL_CPUS" ]; then
                MPI_ARGS=(-bind-to "hwthread:${OMP_THREADS}")
            else
                MPI_ARGS=(-bind-to none)
            fi
        fi
    fi

    echo "Running in $RUN_DIR with $MPI_RANKS MPI ranks x $OMP_THREADS OpenMP threads (binding: ${MPI_ARGS[*]:-default}, OMP_PLACES=$OMP_PLACES_VAL, OMP_PROC_BIND=$OMP_PROC_BIND_VAL)"
    OMP_NUM_THREADS="$OMP_THREADS" OMP_PLACES="$OMP_PLACES_VAL" OMP_PROC_BIND="$OMP_PROC_BIND_VAL" \
        mpirun -np "$MPI_RANKS" ${MPI_ARGS[@]+"${MPI_ARGS[@]}"} ./beren3d
else
    if [ "$MPI_RANKS" -gt 1 ]; then
        echo "Ошибка: ./beren3d собран без MPI, запуск с MPI_RANKS=$MPI_RANKS невозможен" >&2
        exit 1
    fi
    echo "Running in $RUN_DIR with $np OpenMP threads (no MPI)"
    OMP_NUM_THREADS="$np" OMP_PLACES="${OMP_PLACES:-cores}" OMP_PROC_BIND="${OMP_PROC_BIND:-close}" ./beren3d
fi
