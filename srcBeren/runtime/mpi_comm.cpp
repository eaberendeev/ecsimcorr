#include "runtime/mpi_comm.h"

#include <algorithm>
#include <limits>

namespace Mpi {

DomainDecomp::DomainDecomp(const Vector3I& size) : global_size(size) {
    const int nprocs = num_procs();
    const int n1 = size.x();
    const int n2 = size.y();
    const int n3 = size.z();
    Vector3I best_procs(1, 1, 1);
    int best_score = std::numeric_limits<int>::max();
    int64_t best_sq_score = std::numeric_limits<int64_t>::max();
    for (int tx = 1; tx <= nprocs; ++tx) {
        if (nprocs % tx != 0) {
            continue;
        }
        for (int ty = 1; ty <= nprocs / tx; ++ty) {
            if ((nprocs / tx) % ty != 0) {
                continue;
            }
            const int tz = nprocs / (tx * ty);
            const int64_t dx = (n1 + tx - 1) / tx;
            const int64_t dy = (n2 + ty - 1) / ty;
            const int64_t dz = (n3 + tz - 1) / tz;
            const int score = static_cast<int>(std::max({dx, dy, dz}));
            const int64_t sq_score = dx * dx + dy * dy + dz * dz;
            // On ties prefer larger tz (symmetric along Z for cylindrical traps).
            if (score < best_score || (score == best_score && sq_score < best_sq_score) ||
                (score == best_score && sq_score == best_sq_score && tz > best_procs.z())) {
                best_score = score;
                best_sq_score = sq_score;
                best_procs = Vector3I(tx, ty, tz);
            }
        }
    }
    procs = best_procs;
    const std::pair<Vector3I, Vector3I> box = box_of(proc_rank());
    local_begin = box.first;
    local_end = box.second;
}

}   // namespace Mpi
