#pragma once

// Dense per-cell blocks of the mass matrix: the response points of one grid
// cell whose electric weights start at the same nodes are summed into one
// dense W^T T W block, which is added to the stencil matrix once.

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <vector>

#include "core/vector3.h"
#include "coupling/shape.h"
#include "yee_stencil_matrix.h"

namespace eccapfim_mass {
// Point weights of the Yee electric field in grid units r. Along axis a the
// component E_a lives on the half-integer nodes, with linear S1 on two of
// them; across a the other components live on the integer nodes, with
// quadratic S2 on three (Across = 3, the weights of the orbit kernels) or
// linear S1 on two (Across = 2, a narrower preconditioner). The weight of E_c
// at the node first<c>(a) + n_a is the product over the axes of weight<c>(a, n_a).
template <int Across>
struct ElectricWeights {
    static_assert(Across == 2 || Across == 3, "S1 or S2 across the component");
    int along_first[3];
    int across_first[3];
    double along[3][2];
    double across[3][Across];

    explicit ElectricWeights(const Vector3R& r) {
        for (int a = 0; a < 3; ++a) {
            along_first[a] = static_cast<int>(std::floor(r[a] - 0.5));
            for (int n = 0; n < 2; ++n) along[a][n] = Shape(r[a] - (along_first[a] + n + 0.5));
            if constexpr (Across == 3) {
                across_first[a] = static_cast<int>(std::floor(r[a] + 0.5)) - 1;
                for (int n = 0; n < 3; ++n) across[a][n] = Shape2(r[a] - (across_first[a] + n));
            } else {
                across_first[a] = static_cast<int>(std::floor(r[a]));
                for (int n = 0; n < 2; ++n) across[a][n] = Shape(r[a] - (across_first[a] + n));
            }
        }
    }

    template <int C>
    static constexpr int width(int a) {
        return a == C ? 2 : Across;
    }

    template <int C>
    int first(int a) const {
        return a == C ? along_first[a] : across_first[a];
    }

    template <int C>
    double weight(int a, int n) const {
        return a == C ? along[a][n] : across[a][n];
    }
};

// W^T T W summed over the points of a grid cell, kept per set of first nodes
// (eight sets at most: the half of the cell on every axis). Add the points of
// one cell, then flush() them into the matrix rows, which the caller keeps
// disjoint between threads.
template <int Across>
class CellBlocks {
   public:
    // Nodes of one component: two along it, Across on the two other axes.
    static constexpr int kNodes = 2 * Across * Across;

    void add(const Vector3R& r, const Eigen::Matrix3d& response) {
        const ElectricWeights<Across> w(r);
        Block& block = find(w);
        double weights[3][kNodes];
        node_weights<0>(w, weights[0]);
        node_weights<1>(w, weights[1]);
        node_weights<2>(w, weights[2]);
        for (int c1 = 0; c1 < 3; ++c1)
            for (int c2 = 0; c2 < 3; ++c2)
                for (int n1 = 0; n1 < kNodes; ++n1) {
                    const double factor = response(c1, c2) * weights[c1][n1];
                    double* row = block.values[c1][c2][n1];
                    for (int n2 = 0; n2 < kNodes; ++n2) row[n2] += factor * weights[c2][n2];
                }
    }

    // `row_of(node, c)`: the matrix row of E_c at `node`, or -1 if it has no
    // plasma response.
    template <typename RowOf>
    void flush(YeeStencilMatrix& matrix, const RowOf& row_of) {
        for (int b = 0; b < used_; ++b) {
            add_component_rows<0>(matrix, row_of, blocks_[b]);
            add_component_rows<1>(matrix, row_of, blocks_[b]);
            add_component_rows<2>(matrix, row_of, blocks_[b]);
        }
        used_ = 0;
    }

   private:
    struct Block {
        int first[3][3];   // first node of E_c on axis a
        double values[3][3][kNodes][kNodes];
    };

    std::vector<Block> blocks_;
    int used_ = 0;

    template <int C>
    static void first_nodes(const ElectricWeights<Across>& w, int first[3]) {
        for (int a = 0; a < 3; ++a) first[a] = w.template first<C>(a);
    }

    Block& find(const ElectricWeights<Across>& w) {
        int first[3][3];
        first_nodes<0>(w, first[0]);
        first_nodes<1>(w, first[1]);
        first_nodes<2>(w, first[2]);
        for (int b = 0; b < used_; ++b)
            if (std::equal(&first[0][0], &first[0][0] + 9, &blocks_[b].first[0][0]))
                return blocks_[b];
        if (used_ == static_cast<int>(blocks_.size()))
            blocks_.emplace_back();
        Block& block = blocks_[used_++];
        std::copy(&first[0][0], &first[0][0] + 9, &block.first[0][0]);
        std::fill(&block.values[0][0][0][0], &block.values[0][0][0][0] + 9 * kNodes * kNodes, 0.0);
        return block;
    }

    // Node weights of E_C, x-major over its (width(0), width(1), width(2)) nodes.
    template <int C>
    static void node_weights(const ElectricWeights<Across>& w, double* weights) {
        using W = ElectricWeights<Across>;
        int n = 0;
        for (int i = 0; i < W::template width<C>(0); ++i)
            for (int j = 0; j < W::template width<C>(1); ++j)
                for (int k = 0; k < W::template width<C>(2); ++k)
                    weights[n++] = w.template weight<C>(0, i) * w.template weight<C>(1, j) * w.template weight<C>(2, k);
    }

    // Adds the values of E_C2 of the row `n1` of E_C1 at `node`, as contiguous runs along z.
    template <int C1, int C2>
    static void add_row_block(YeeStencilMatrix& matrix, int row, const int node[3], const Block& block, int n1) {
        using W = ElectricWeights<Across>;
        const int* first = block.first[C2];
        const double* values = block.values[C1][C2][n1];
        for (int i = 0; i < W::template width<C2>(0); ++i)
            for (int j = 0; j < W::template width<C2>(1); ++j) {
                double* run = matrix.slot_run(row, C1, C2, first[0] + i - node[0], first[1] + j - node[1],
                                              first[2] - node[2], W::template width<C2>(2));
                const double* source = values + (i * W::template width<C2>(1) + j) * W::template width<C2>(2);
                for (int k = 0; k < W::template width<C2>(2); ++k) run[k] += source[k];
            }
    }

    template <int C1, typename RowOf>
    static void add_component_rows(YeeStencilMatrix& matrix, const RowOf& row_of, const Block& block) {
        using W = ElectricWeights<Across>;
        const int* first = block.first[C1];
        int n1 = 0;
        for (int i = 0; i < W::template width<C1>(0); ++i)
            for (int j = 0; j < W::template width<C1>(1); ++j)
                for (int k = 0; k < W::template width<C1>(2); ++k, ++n1) {
                    const int node[3] = {first[0] + i, first[1] + j, first[2] + k};
                    const int row = row_of(node, C1);
                    if (row < 0)
                        continue;
                    add_row_block<C1, 0>(matrix, row, node, block, n1);
                    add_row_block<C1, 1>(matrix, row, node, block, n1);
                    add_row_block<C1, 2>(matrix, row, node, block, n1);
                }
    }
};
}   // namespace eccapfim_mass
