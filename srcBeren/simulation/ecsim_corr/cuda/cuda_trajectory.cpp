#include "cuda_trajectory.h"

#include <memory>
#include <vector>

#include "coupling/esirkepov.h"
#include "coupling/gather.h"
#include "cuda_trajectory_kernel.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"
#include "simulation/ecsim_corr/algorithms_ecsim_corr.h"

namespace ecsim_cuda {
namespace {
class CollectSegment {
   public:
    explicit CollectSegment(std::vector<CurrentSegment>& segments) : segments_(segments) {
    }

    void operator()(const Stencil3D<trajectory_nodes>& start, const Stencil3D<trajectory_nodes>& end, bool) const {
        CurrentSegment segment;
        segment.storage_origin = to_storage_index(start.origin);
        for (int axis = 0; axis < 3; ++axis) {
            for (int node = 0; node < trajectory_nodes; ++node) {
                segment.start[axis][node] = start(node, static_cast<Axis>(axis));
                segment.end[axis][node] = end(node, static_cast<Axis>(axis));
            }
        }
        segments_.push_back(segment);
    }

   private:
    std::vector<CurrentSegment>& segments_;
};

double advance(ParticlesArray& species, const Field3d* electric, const Field3d* magnetic, double dt, double half_dt,
               Field3d& current, const PathPolicy& policy) {
    RECORD_TIMER;
    static_assert(SHAPE_CH == ShapeType::Quadratic);
    constexpr int cells_per_batch = 1024;
    constexpr std::size_t particles_per_batch = 65536;
    const Domain& domain = species.get_domain();
    const Grid& grid = domain.grid;
    const Vector3R cell_size = domain.cell_size();
    const Vector3I strides(grid.vind(1, 0, 0, 0), grid.vind(0, 1, 0, 0), grid.vind(0, 0, 1, 0));
    const double charge = species.charge();
    const double mpw = species.mpw();
    const double qm = charge / species.mass();
    const Vector3R scale(charge * cell_size.x() / (6.0 * half_dt) * mpw, charge * cell_size.y() / (6.0 * half_dt) * mpw,
                         charge * cell_size.z() / (6.0 * half_dt) * mpw);
    require_gather_grid(current, grid);
    if (electric != nullptr) {
        require_gather_grid(*electric, grid);
        require_gather_grid(*magnetic, grid);
    }

    std::unique_ptr<TrajectoryCurrent> device_current;
    std::vector<int> cells;
    std::vector<std::vector<CurrentSegment>> segments(omp_get_max_threads());
    std::vector<CurrentSegment> batch_segments;
    double predictor_power = 0.0;
    for (int next = 0; next < species.size();) {
        cells.clear();
        std::size_t particles = 0;
        while (next < species.size() && std::ssize(cells) < cells_per_batch && particles < particles_per_batch) {
            const int cell = next++;
            if (species(cell).empty()) {
                continue;
            }
            cells.push_back(cell);
            particles += species(cell).size();
        }
        if (cells.empty()) {
            continue;
        }
        for (std::vector<CurrentSegment>& thread_segments : segments) {
            thread_segments.clear();
        }
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : predictor_power)
        for (int i = 0; i < std::ssize(cells); ++i) {
            const CollectSegment collect(segments[omp_get_thread_num()]);
            for (Particle& particle : species(cells[i])) {
                const Vector3R start = particle.coord;
                const Vector3R local = domain.to_cell_coordinates(start);
                const Vector3I origin = checked_floor_index(local);
                const Stencil3D<trajectory_nodes> start_shape =
                    make_stencil_at<Shape2, trajectory_nodes>(local, deposition_origin(origin));
                if (electric != nullptr) {
                    const Vector3R old_velocity = particle.velocity;
                    const Vector3I shifted = linear_half_shifted_origin(local, origin);
                    const Stencil3D<2> no = make_linear_stencil_at(local, origin);
                    const Stencil3D<2> sh = make_linear_stencil_at(local, shifted, Vector3R::Constant(0.5));
                    const Vector3R electric_at_particle = gather_quadratic_electric(*electric, start_shape, sh);
                    const Vector3R magnetic_at_particle = interpolateB(*magnetic, no, sh);
                    borisPusher::update_vEB(particle, qm, electric_at_particle, magnetic_at_particle, dt);
                    predictor_power +=
                        mpw * charge * 0.5 * (old_velocity + particle.velocity).dot(electric_at_particle);
                }
                particle.move(half_dt);
                visit_current_path<Shape2>(start_shape, start, particle, domain, policy, collect);
            }
        }
        if (!device_current) {
            const Vector3I periods(policy.periodic[0] ? domain.num_cells(0) : 0,
                                   policy.periodic[1] ? domain.num_cells(1) : 0,
                                   policy.periodic[2] ? domain.num_cells(2) : 0);
            device_current = std::make_unique<TrajectoryCurrent>(domain.size(), strides, periods, scale,
                                                                 current.data().data(), current.size());
        }
        // One upload and one launch per batch: a per-thread transfer would
        // synchronize the device once per OpenMP thread.
        batch_segments.clear();
        for (const std::vector<CurrentSegment>& thread_segments : segments) {
            batch_segments.insert(batch_segments.end(), thread_segments.begin(), thread_segments.end());
        }
        device_current->add(batch_segments.data(), batch_segments.size());
    }
    if (device_current) {
        device_current->download(current.data().data());
    }
    return predictor_power;
}
}   // namespace

void drift_and_deposit(ParticlesArray& particles, double half_dt, Field3d& current, const PathPolicy& policy) {
    advance(particles, nullptr, nullptr, 0.0, half_dt, current, policy);
}

void push_and_deposit(ParticlesArray& particles, const Field3d& electric, const Field3d& magnetic, double dt,
                      double half_dt, Field3d& current, double& predictor_power, const PathPolicy& policy) {
    predictor_power += advance(particles, &electric, &magnetic, dt, half_dt, current, policy);
}
}   // namespace ecsim_cuda
