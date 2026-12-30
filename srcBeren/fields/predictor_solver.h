#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "core/vector3.h"
#include "response_couplings.h"
#include "solverSLE.h"

class Domain;

// The double operator stays in the field system. Rebuild the float coefficients
// after each assembly, then reuse them for all right-hand sides of this step.
class PredictorSolver {
   public:
    void prepare(const Operator& matrix, const Operator& pattern, const std::vector<int>& storage,
                 const std::vector<int>& unknown_index, const Domain& domain, const std::array<bool, 3>& periodic,
                 int pattern_generation);
    double solve(const Field3d& rhs, Field3d& solution);

    bool has_stencil_rows() const {
        return has_packed_blocks_;
    }

    void multiply(const Field3dFp32& x, Field3dFp32& result) const;

   private:
    static constexpr int lanes = 16;
    static constexpr int components = 3;
    static constexpr int width = response_couplings::coupling_width;
    static constexpr int span = components * lanes;

    struct Block {
        int begin;
        int end;
        int64_t offset;
        int64_t padded_node;    // Negative for rows that retain the CSR column indices.
        int64_t order_offset;   // -2: no fast order, -1: canonical identity, >=0: slot_order_ offset.
    };

    void rebuild_plan(const Operator& matrix, const Operator& pattern, const std::vector<int>& storage,
                      const std::vector<int>& unknown_index, const Domain& domain, const std::array<bool, 3>& periodic);

    std::vector<Block> blocks_;
    std::vector<float> coefficients_;
    // Component-major halo input: [component][padded node].
    std::vector<int> padded_source_;
    mutable std::vector<float> input_;
    std::vector<uint8_t> slot_order_;
    std::array<std::array<int64_t, width>, components> shifts_;
    std::vector<Vector3I> node_coords_;
    std::array<int, 3> cells_{};
    std::array<bool, 3> periodic_{};
    int64_t padded_nodes_ = 0;
    bool has_packed_blocks_ = false;

    // A plan belongs to one field system. Assembly changes values every
    // step, but only a new response generation changes the stencil layout.
    const Operator* pattern_ = nullptr;
    int plan_pattern_generation_ = -1;
    const Operator* matrix_ = nullptr;
    RefinementBuffers buffers_;
};
