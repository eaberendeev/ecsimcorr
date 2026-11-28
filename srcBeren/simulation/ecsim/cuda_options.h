#pragma once

#include "runtime/env_options.h"

namespace ecsim_cuda {
inline bool stage_enabled(const char* variable) {
    const static bool all = envOptions::getenvParsed<bool>("BEREN_ECSIM_CUDA", false);
    const bool enabled = envOptions::getenvParsed<bool>(variable, all);
#ifndef BEREN_ENABLE_CUDA
    if (enabled)
        throw std::runtime_error(std::string(variable) + " requires a build with ENABLE_CUDA=ON");
#endif
    return enabled;
}
}   // namespace ecsim_cuda
