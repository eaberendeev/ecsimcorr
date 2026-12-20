#!/bin/bash
#SBATCH --job-name=beren-profile
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:a100:1
#SBATCH --time=00:45:00
#SBATCH --output=beren-profile-%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
repo=$PWD
build=$(realpath -m "${BEREN_CUDA_PROFILE_BUILD_DIR:-$repo/_build_cuda_profile}")
threads=${SLURM_CPUS_PER_TASK:-8}
tool=${BEREN_PROFILE_TOOL:-nsys}
workload=${BEREN_PROFILE_WORKLOAD:-cylinder}
scheme=${BEREN_PROFILE_SCHEME:-ecsim_corr}
steps=${BEREN_PROFILE_STEPS:-10}
start=${BEREN_CUDA_PROFILE_START:-3}
end=${BEREN_CUDA_PROFILE_END:-$steps}
read -r -a cells <<< "${BEREN_PROFILE_CELLS:-24 24 24}"
if ! [[ $start =~ ^[1-9][0-9]*$ && $end =~ ^[1-9][0-9]*$ && $steps =~ ^[1-9][0-9]*$ ]] ||
   (( start > end || end > steps )); then
    printf 'Expected 1 <= capture start <= end <= steps\n' >&2
    exit 2
fi

case "$tool" in
    nsys) default_backends='cpu hybrid wmma resident' ;;
    ncu) default_backends=resident ;;
    none) default_backends='cpu hybrid wmma resident' ;;
    *) printf 'Unknown profiler: %s\n' "$tool" >&2; exit 2 ;;
esac
read -r -a backends <<< "${BEREN_PROFILE_BACKENDS:-$default_backends}"
case "$workload" in
    sparse|mixed|dense|cylinder|cylinder-sparse) ;;
    *) printf 'Unknown CUDA profiling workload: %s\n' "$workload" >&2; exit 2 ;;
esac
case "$scheme" in
    ecsim|ecsim_corr) ;;
    *) printf 'Unknown CUDA profiling scheme: %s\n' "$scheme" >&2; exit 2 ;;
esac
if [[ $tool != none ]]; then
    command -v "$tool" >/dev/null || { printf '%s is missing from PATH\n' "$tool" >&2; exit 2; }
fi
gpu=false
for backend in "${backends[@]}"; do
    case "$backend" in
        cpu) ;;
        hybrid|wmma|resident|resident-csr|resident-host-bicgstab|resident-batched) gpu=true ;;
        *) printf 'Unknown backend: %s\n' "$backend" >&2; exit 2 ;;
    esac
done

unset BEREN_ECSIM_CUDA BEREN_ECSIM_RESIDENT BEREN_CUDA_RESPONSE BEREN_CUDA_RESPONSE_WMMA
unset BEREN_CUDA_PARTICLE_PUSH BEREN_CUDA_FIELD_SOLVER BEREN_CUDA_TRAJECTORY
unset BEREN_CUDA_BATCHED_BICGSTAB BEREN_CUDA_BICGSTAB_GRAPH
unset BEREN_CUDA_RESIDENT_PREDICTOR_CSR
unset BEREN_CUDA_PROFILE_START BEREN_CUDA_PROFILE_END
cmake_args=(-DCMAKE_BUILD_TYPE=Release -DENABLE_CUDA=ON -DENABLE_CUDA_LINEINFO=ON -DUSE_TIMERS=OFF)
if [[ -n ${CUDACXX:-} ]]; then
    cmake_args+=("-DCMAKE_CUDA_COMPILER=$CUDACXX")
elif [[ ! -f "$build/CMakeCache.txt" && -x /usr/local/cuda/bin/nvcc ]]; then
    cmake_args+=(-DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc)
fi
cmake -S "$repo/srcBeren" -B "$build" "${cmake_args[@]}"
cmake --build "$build" --parallel "$threads" --target beren3d

artifacts=$(mktemp -d "$build/profile.${SLURM_JOB_ID:-local}.XXXXXX")
printf 'Profiling results: %s\n' "$artifacts"
if [[ $tool != none ]]; then
    "$tool" --version
fi
{
    if git rev-parse --verify HEAD 2>/dev/null; then
        git status --short
    else
        printf 'source_revision=%s\n' "${BEREN_PROFILE_REVISION:-unknown}"
    fi
    printf 'tool=%s scheme=%s workload=%s cells=%s steps=%s capture=%s..%s threads=%s mixed=%s\n' \
        "$tool" "$scheme" "$workload" "${cells[*]}" "$steps" "$start" "$end" "$threads" "${USE_MIXED_PRECISION:-1}"
    if $gpu && command -v nvidia-smi >/dev/null; then
        nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv
    fi
} > "$artifacts/run-info.txt"

mkdir "$artifacts/config"
ppc=()
if [[ -n ${BEREN_PROFILE_PPC:-} ]]; then
    ppc=(-ppc "$BEREN_PROFILE_PPC")
fi
(
    cd "$artifacts/config"
    python3 "$repo/configs/perf/generic_config.py" -machine desktop -type "$workload" -scheme "$scheme" \
        -cells "${cells[@]}" -steps "$steps" -threads "$threads" "${ppc[@]}"
)
export OMP_NUM_THREADS=$threads
export OMP_PROC_BIND=close OMP_PLACES=cores
for backend in "${backends[@]}"; do
    mkdir "$artifacts/$backend"
    cp "$artifacts/config/"* "$artifacts/$backend/"
    (
        cd "$artifacts/$backend"
        case "$backend" in
            hybrid) export BEREN_ECSIM_CUDA=1 ;;
            wmma) export BEREN_ECSIM_CUDA=1 BEREN_CUDA_RESPONSE_WMMA=1 ;;
            resident) export BEREN_ECSIM_RESIDENT=1 ;;
            resident-csr) export BEREN_ECSIM_RESIDENT=1 BEREN_CUDA_RESIDENT_PREDICTOR_CSR=1 ;;
            resident-host-bicgstab) export BEREN_ECSIM_RESIDENT=1 BEREN_CUDA_BATCHED_BICGSTAB=0 ;;
            resident-batched) export BEREN_ECSIM_RESIDENT=1 BEREN_CUDA_BICGSTAB_GRAPH=0 ;;
        esac
        if [[ $backend == cpu || $tool == none ]]; then
            "$build/beren3d"
        else
            export BEREN_CUDA_PROFILE_START=$start BEREN_CUDA_PROFILE_END=$end
            if [[ $tool == nsys ]]; then
                nsys profile --trace=cuda,nvtx,osrt --sample=none --cpuctxsw=none \
                    --cuda-graph-trace="${BEREN_PROFILE_GRAPH_TRACE:-graph}" \
                    --capture-range=cudaProfilerApi --capture-range-end=stop --stats=true \
                    --output=timeline "$build/beren3d" || exit $?
                [[ -s timeline.nsys-rep || -s timeline.qdrep ]] || exit 1
            else
                ncu --profile-from-start off --kernel-name-base function \
                    --kernel-name "${BEREN_PROFILE_KERNEL:-regex:^assemble(_response_tiles)?$}" \
                    --launch-count "${BEREN_PROFILE_LAUNCH_COUNT:-2}" --set "${BEREN_PROFILE_NCU_SET:-basic}" \
                    --export kernels "$build/beren3d" || exit $?
                [[ -s kernels.ncu-rep ]] || exit 1
            fi
        fi
    ) > "$artifacts/$backend/run.log" 2>&1 || {
        tail -n 50 "$artifacts/$backend/run.log" >&2
        exit 1
    }
done

python3 - "$artifacts" "$start" "$end" "${backends[@]}" <<'PY' | tee "$artifacts/step-times.tsv"
from pathlib import Path
from statistics import median
import re
import sys

artifacts = Path(sys.argv[1])
start, end = map(int, sys.argv[2:4])
print("backend\tsteps\tmedian_seconds")
for backend in sys.argv[4:]:
    log = (artifacts / backend / "beren3d.log").read_text()
    samples = [float(seconds) for step, seconds in
               re.findall(r"^\[(\d+)\] Step wall time: (\S+) s$", log, re.MULTILINE)
               if start <= int(step) <= end]
    if len(samples) != end - start + 1:
        raise SystemExit(f"{backend}: step timings are incomplete")
    print(f"{backend}\t{len(samples)}\t{median(samples):.9g}")
PY
