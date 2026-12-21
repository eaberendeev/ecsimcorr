#include "corrector_solver.h"

void CorrectorSolver::prepare(const Operator& matrix) {
    RECORD_TIMER;
    assert(matrix.isCompressed() && matrix.rows() == matrix.cols());
    matrix_ = &matrix;
    if (envOptions::useMixedPrecision()) {
        copy_float_coefficients(matrix, coefficients_);
    }
}
