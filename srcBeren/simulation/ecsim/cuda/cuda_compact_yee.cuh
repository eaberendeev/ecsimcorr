#pragma once

#include "cuda_yee_stencil.h"

namespace ecsim_cuda {
// The compact operator is R (I + dt^2/4 curlB curlE) P. R takes
// periodic owner rows and P expands their values to the ghost images.
struct CompactYeeOperator {
    YeeCurl curl_e, curl_b;
    const int* owner;
    const int* unknown;
    double curl_scale;
    const unsigned char* identity_rows;

    template <typename T>
    struct CompactField {
        const int* unknown;
        const T* values;

        BEREN_HOST_DEVICE double operator()(int row) const {
            const int index = unknown[row];
            return index >= 0 ? values[index] : 0.0;
        }
    };

    template <typename T>
    struct ElectricCurl {
        const YeeCurl& curl;
        const CompactField<T>& field;

        BEREN_HOST_DEVICE double operator()(int row) const {
            return curl.apply_field(row, field);
        }
    };

    struct UnitField {
        const int* unknown;
        int target_row;

        BEREN_HOST_DEVICE double operator()(int row) const {
            return unknown[row] == target_row ? 1.0 : 0.0;
        }
    };

    struct UnitElectricCurl {
        const YeeCurl& curl;
        UnitField field;

        BEREN_HOST_DEVICE double operator()(int row) const {
            return curl.apply_field(row, field);
        }
    };

    template <typename T>
    BEREN_HOST_DEVICE double apply(int row, const T* values) const {
        if (identity_rows != nullptr && identity_rows[row] != 0)
            return values[row];
        const CompactField<T> field{unknown, values};
        const ElectricCurl<T> magnetic{curl_e, field};
        return values[row] + curl_scale * curl_b.apply_field(owner[row], magnetic);
    }

    BEREN_HOST_DEVICE double diagonal(int row) const {
        if (identity_rows != nullptr && identity_rows[row] != 0)
            return 1.0;
        const UnitField field{unknown, row};
        const UnitElectricCurl magnetic{curl_e, field};
        return 1.0 + curl_scale * curl_b.apply_field(owner[row], magnetic);
    }
};

}   // namespace ecsim_cuda
