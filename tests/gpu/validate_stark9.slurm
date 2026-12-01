#!/bin/bash
#SBATCH --job-name=beren-cuda
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:a100:1
#SBATCH --time=00:30:00
#SBATCH --output=beren-cuda-%j.log

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
unset BEREN_ECSIM_CUDA BEREN_ECSIM_RESIDENT BEREN_CUDA_RESPONSE BEREN_CUDA_RESPONSE_WMMA
unset BEREN_CUDA_PARTICLE_PUSH BEREN_CUDA_FIELD_SOLVER BEREN_CUDA_TRAJECTORY
unset BEREN_CUDA_BATCHED_BICGSTAB BEREN_CUDA_BICGSTAB_GRAPH BEREN_CUDA_ASYNC_REFINEMENT
unset BEREN_CUDA_STATIC_SELL BEREN_CUDA_RESIDENT_PREDICTOR_CSR
unset BEREN_CUDA_EXACT_CELL_SCALING
unset BEREN_CUDA_FP32_RESPONSE BEREN_CUDA_MATRIX_FREE_OPEN_CORRECTOR
unset BEREN_CUDA_PROFILE_START BEREN_CUDA_PROFILE_END
build=${BEREN_CUDA_BUILD_DIR:-"$PWD/_build_cuda"}
cmake -S srcBeren -B "$build" -DCMAKE_BUILD_TYPE=Release -DENABLE_CUDA=ON -DBUILD_TESTS=ON \
    -DCMAKE_CUDA_COMPILER="${CUDACXX:-/usr/local/cuda/bin/nvcc}"
targets=(beren3d ecsim_cuda_field_solver ecsim_cuda_particle_push ecsim_cuda_trajectory ecsim_cuda_response
         lmat2_assembly kernel_invariants operator_invariants
         simulation_scenarios simulation_invariants wall_scenarios reflected_current
         simulation_restart collision_configuration)
cmake --build "$build" --parallel "$SLURM_CPUS_PER_TASK" --target "${targets[@]}"

nvidia-smi --query-gpu=name,driver_version --format=csv
artifacts=$(mktemp -d "$build/cuda-check.XXXXXX")
printf 'Validation reports and reference states: %s\n' "$artifacts"

BEREN_CUDA_RESPONSE=1 BEREN_CUDA_RESPONSE_WMMA=0 ctest --test-dir "$build" --output-on-failure \
    -R '^(lmat2_assembly|kernel_invariants|operator_invariants)$'
# The ecsim_cuda_* unit tests pin their own backend switches in CTest
# (ENVIRONMENT overrides the shell), so the prefix below only affects the
# simulation-level tests in this list.
BEREN_ECSIM_CUDA=1 BEREN_CUDA_RESPONSE_WMMA=1 ctest --test-dir "$build" --output-on-failure \
    -R '^(lmat2_assembly|kernel_invariants|operator_invariants|simulation_scenarios|simulation_invariants|wall_scenarios|reflected_current|simulation_restart|collision_configuration|ecsim_cuda_field_solver|ecsim_cuda_particle_push|ecsim_cuda_trajectory|ecsim_cuda_response|ecsim_cuda_response_wmma)$'
BEREN_ECSIM_RESIDENT=1 ctest --test-dir "$build" --output-on-failure \
    -R '^(simulation_restart|simulation_scenarios|wall_scenarios)$'

for precision in fp64 mixed; do
    precision_args=()
    if [[ $precision == mixed ]]; then
        precision_args+=(--mixed-precision)
    fi
    common=(--binary "$build/beren3d" --schemes ecsim ecsim_corr --threads 2 "${precision_args[@]}")
    BEREN_ECSIM_CUDA=0 python3 tests/integration/validate_physics.py "${common[@]}" \
        --output "$artifacts/cpu-$precision" --save-reference "$artifacts/reference-$precision"
    BEREN_ECSIM_CUDA=1 BEREN_CUDA_RESPONSE_WMMA=1 python3 tests/integration/validate_physics.py "${common[@]}" \
        --output "$artifacts/gpu-$precision" --reference "$artifacts/reference-$precision" \
        --reference-atol 1e-12 --reference-rtol 1e-9
    BEREN_ECSIM_RESIDENT=1 python3 tests/integration/validate_physics.py "${common[@]}" \
        --output "$artifacts/resident-$precision" --reference "$artifacts/reference-$precision" \
        --reference-atol 1e-12 --reference-rtol 1e-9
    BEREN_ECSIM_RESIDENT=1 BEREN_CUDA_RESIDENT_PREDICTOR_CSR=1 \
        python3 tests/integration/validate_physics.py "${common[@]}" \
        --output "$artifacts/resident-csr-$precision" --reference "$artifacts/reference-$precision" \
        --reference-atol 1e-12 --reference-rtol 1e-9
done

python3 tests/gpu/check_resident_options.py --binary "$build/beren3d" --output "$artifacts/resident-options"

BEREN_CUDA_FP32_RESPONSE=1 BEREN_CUDA_MATRIX_FREE_OPEN_CORRECTOR=1 \
    python3 tests/gpu/check_resident_options.py --open-only --binary "$build/beren3d" \
    --output "$artifacts/resident-open-yee"
