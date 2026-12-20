#include "cuda_particle_push.h"

#include <memory>
#include <vector>

#include "coupling/gather.h"
#include "cuda_particle_push_kernel.h"
#include "cuda_point_stencil_host.h"
#include "particles/particle_array.h"
#include "runtime/profiler.h"

namespace ecsim_cuda {
double push_velocities(ParticlesArray& species, const Field3d& electric, const Field3d& magnetic, double dt,
                       bool measure_work, bool compatible_electric) {
    RECORD_TIMER;
    if (species.is_neutral()) {
        return 0.0;
    }
    const Domain& domain = species.get_domain();
    require_gather_grid(electric, domain.grid);
    require_gather_grid(magnetic, domain.grid);
    const double alpha = dt * (species.charge() / species.mass());
    const double work_scale = measure_work ? 0.5 * species.mpw() * species.charge() : 0.0;
    constexpr std::size_t batch_size = 65536;
    std::unique_ptr<PushFields> fields;
    std::vector<Particle*> pointers;
    std::vector<PointParticle> input;
    std::vector<QuadraticAcross> across;
    std::vector<PushedParticle> output;
    double predictor_power = 0.0;
    for (int cell = 0; cell < species.size();) {
        pointers.clear();
        while (cell < species.size() && pointers.size() < batch_size) {
            for (Particle& particle : species(cell)) {
                pointers.push_back(&particle);
            }
            ++cell;
        }
        if (pointers.empty()) {
            continue;
        }
        if (!fields) {
            fields = std::make_unique<PushFields>(electric.data().data(), magnetic.data().data(), electric.size(),
                                                  vector_field_strides(domain.grid));
        }
        input.resize(pointers.size());
        output.resize(pointers.size());
#pragma omp parallel for schedule(static)
        for (std::size_t index = 0; index < pointers.size(); ++index) {
            input[index] = {point_stencil(pointers[index]->coord, domain), pointers[index]->velocity};
        }
        if (compatible_electric) {
            across.resize(pointers.size());
#pragma omp parallel for schedule(static)
            for (std::size_t index = 0; index < pointers.size(); ++index) {
                across[index] = point_quadratic_across(pointers[index]->coord, domain);
            }
        }
        fields->update(input.data(), compatible_electric ? across.data() : nullptr, input.size(), alpha, work_scale,
                       output.data());
        for (std::size_t index = 0; index < pointers.size(); ++index) {
            pointers[index]->velocity = output[index].velocity;
            predictor_power += output[index].power;
        }
    }
    return predictor_power;
}
}   // namespace ecsim_cuda
