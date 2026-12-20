#pragma once

#include <stdexcept>
#include <vector>

#include "core/vector3.h"

namespace ecsim_cuda {
// A Yee curl row is either inactive or a pair of nearest-neighbor differences.
// At storage edges a periodic neighbor moves by one physical period.
// Bit 0 marks an active row. Bits 1 and 2 mark wrapped neighbors.
struct YeeCurl {
    Vector3I step;
    Vector3I periodic_step;
    Vector3R inverse_cell_size;
    const unsigned char* row_flags;

    struct StorageField {
        const double* data;

        BEREN_HOST_DEVICE double operator()(int row) const {
            return data[row];
        }
    };

    BEREN_HOST_DEVICE double apply(int row, const double* field) const {
        return apply_field(row, StorageField{field});
    }

    template <typename Field>
    BEREN_HOST_DEVICE double apply_field(int row, const Field& field) const {
        const unsigned char flags = row_flags[row];
        if (flags == 0) {
            return 0.0;
        }
        const int component = row % 3;
        const int a = (component + 1) % 3, b = (component + 2) % 3;
        const int da = (flags & 2) != 0 ? periodic_step[a] : step[a];
        const int db = (flags & 4) != 0 ? periodic_step[b] : step[b];
        const int base = row - component;
        const double diff_a = field(base + da + b) - field(base + b);
        const double diff_b = field(base + db + a) - field(base + a);
        return inverse_cell_size[a] * diff_a - inverse_cell_size[b] * diff_b;
    }
};

template <int Direction>
inline YeeCurl yee_curl(const Vector3I& strides, const Vector3I& periods, const Vector3R& cell_size,
                        const unsigned char* row_flags) {
    static_assert(Direction == -1 || Direction == 1);
    YeeCurl curl{};
    curl.row_flags = row_flags;
    for (int axis = 0; axis < 3; ++axis) {
        curl.step[axis] = Direction * strides[axis];
        curl.periodic_step[axis] = Direction * (1 - periods[axis]) * strides[axis];
        curl.inverse_cell_size[axis] = Direction / cell_size[axis];
    }
    return curl;
}

template <int Direction>
inline std::vector<unsigned char> yee_curl_flags(int rows, const int* offsets, const Vector3I& strides,
                                                 const Vector3I& size, const Vector3I& periods) {
    static_assert(Direction == -1 || Direction == 1);
    std::vector<unsigned char> flags(rows);
    for (int row = 0; row < rows; ++row) {
        if (offsets[row] == offsets[row + 1]) {
            continue;
        }
        unsigned char flag = 1;
        const int component = row % 3;
        for (int derivative = 1; derivative <= 2; ++derivative) {
            const int axis = (component + derivative) % 3;
            const int coordinate = (row / strides[axis]) % size[axis];
            if (coordinate + Direction < 0 || coordinate + Direction >= size[axis]) {
                if (periods[axis] == 0) {
                    throw std::logic_error("Active Yee curl row crosses a nonperiodic storage edge");
                }
                flag |= 1 << derivative;
            }
        }
        flags[row] = flag;
    }
    return flags;
}
}   // namespace ecsim_cuda
