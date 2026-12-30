#pragma once

#include <vector>

#include "solverSLE.h"

// I-M is constant between field initializations. Keep its CSR indices and double
// coefficients in the field system. Only the float values need a separate copy.
class CorrectorSolver {
   public:
    void prepare(const Operator& matrix);
    double solve(const Field3d& rhs, Field3d& solution);

   private:
    const Operator* matrix_ = nullptr;
    std::vector<float> coefficients_;
    RefinementBuffers buffers_;
};
