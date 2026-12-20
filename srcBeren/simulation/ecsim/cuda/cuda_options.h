#pragma once

#include "runtime/env_options.h"

namespace ecsim_cuda {
inline bool stage_enabled(const char* variable) {
    const static bool all = envOptions::getenvParsed<bool>("BEREN_ECSIM_CUDA", false);
    const bool enabled = envOptions::getenvParsed<bool>(variable, all);
#ifndef BEREN_ENABLE_CUDA
    if (enabled) {
        throw std::runtime_error(std::string(variable) + " requires a build with ENABLE_CUDA=ON");
    }
#endif
    return enabled;
}

// Some part of the ECSIM step runs on the device: the resident pipeline or a staged backend.
inline bool any_stage_enabled() {
    return envOptions::getenvParsed<bool>("BEREN_ECSIM_RESIDENT", false) || stage_enabled("BEREN_CUDA_RESPONSE") ||
           stage_enabled("BEREN_CUDA_FIELD_SOLVER") || stage_enabled("BEREN_CUDA_PARTICLE_PUSH") ||
           stage_enabled("BEREN_CUDA_TRAJECTORY");
}
}   // namespace ecsim_cuda
