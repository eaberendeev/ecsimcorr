#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "grid/domain.h"
#include "particles/particle_array.h"
#include "runtime/profiler.h"
#include "simulation/boundary_conditions.h"
#include "utils/containers.h"

namespace {
// Кандидат на вторичную эмиссию: частица, поглощённая на грани face_, и ключ
// канонического порядка (линейный индекс ячейки), чтобы эмиссия выполнялась
// детерминированно независимо от числа потоков и расписания.
struct EmissionCandidate {
    Particle p;
    Face face;
    int64_t order_key;
};

struct ThreadBoundaryResult {
    BoundaryEmitter emitter;
    SpeciesStepState diag;
    std::vector<EmissionCandidate> candidates;
};

Particle reflect_particle(const Particle& p, Face face, const Domain& domain, const BoundaryConditionHandler& handler) {
    Particle reflected = p;
    reflected.coord = handler.wrap_periodic(domain.geom.reflect_from_face(face, p.coord), domain);
    reflected.velocity = domain.geom.reflect_velocity_from_face(face, p.coord, p.velocity);
    return reflected;
}
}   // namespace

ParticleFateResult BoundaryConditionHandler::classify_particle(const Particle& p, const ParticlesArray& particles,
                                                               const Domain& domain, Face hit_face) const {
    for (const ParticleBoundaryCondition* condition : particle_conditions_) {
        const ParticleFateResult result = condition->classify_particle(p, particles, domain, hit_face);
        if (result.fate != ParticleFate::Unhandled) {
            return result;
        }
    }
    return {};
}

void BoundaryConditionHandler::apply_to_particles(
    ParticlesArray& particles, std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& all_species,
    const Domain& domain, ParticleBoundaryEvents* captured) {
    RECORD_TIMER;

    CellArray<ParticleBin>& data = particles.cells();
    const int ny = data.sizes().y();
    const int nz = data.sizes().z();

    // Двухфазный подход без #pragma omp critical:
    // 1) параллельная фаза — условия классифицируют частицы и пишут только в
    //    локальные (поточные) буферы эмиттера, диагностики и кандидатов;
    // 2) последовательная фаза — слияние поточных буферов и детерминированная
    //    (по каноническому порядку ячеек) вторичная эмиссия.
    const int nthreads = omp_get_max_threads();
    std::vector<ThreadBoundaryResult> thread_results(nthreads);

    // Сортируем один раз до параллельного поиска: записи завершены после
    // барьера депозита, поэтому бинарный поиск не гоняется с ними.
    if (captured) {
        captured->sort_for_lookup();
    }

#pragma omp parallel
    {
        const int tid = omp_get_thread_num();
        ThreadBoundaryResult& local = thread_results[tid];

        // Классификатор частицы: возвращает true, если частица должна быть
        // удалена из ячейки. Не содержит никакого разделяемого состояния — все
        // записи идут в поточный буфер thread_results[tid].
        const auto classifyAndRecord = [&](const Particle& p, int cell_id, int slot_idx, int ix, int iy,
                                           int iz) -> bool {
            if (domain.contains(p.coord)) {
                return false;
            }

            if (periodic_[0] || periodic_[1] || periodic_[2]) {
                Particle p_new = p;
                p_new.coord = wrap_periodic(p.coord, domain);

                if (domain.contains(p_new.coord)) {
                    local.emitter.emit_current_species(p_new);
                    return true;
                }
            }

            const ParticleFateResult* saved = captured ? captured->find(cell_id, slot_idx) : nullptr;
            const ParticleFateResult res = saved ? *saved : classify_particle(p, particles, domain);
            if (res.fate == ParticleFate::Removed) {
                local.diag.add_loss(res.face, get_energy_particle(p.velocity, particles.mass(), particles.mpw()));
                if (!emissions_[static_cast<size_t>(res.face)].empty()) {
                    local.candidates.push_back({p, res.face, (static_cast<int64_t>(ix) * ny + iy) * nz + iz});
                }
            } else if (res.fate == ParticleFate::Reflected) {
                local.emitter.emit_current_species(reflect_particle(p, res.face, domain, *this));
                local.diag.add_reflected(res.face);
            }
            return true;
        };

        const Vector3I begin = data.local_begin();
        const Vector3I extent = data.local_extent();
#pragma omp for collapse(3) schedule(dynamic, 32)
        for (int li = 0; li < extent.x(); ++li) {
            for (int lj = 0; lj < extent.y(); ++lj) {
                for (int lk = 0; lk < extent.z(); ++lk) {
                    const int ix = begin.x() + li;
                    const int iy = begin.y() + lj;
                    const int iz = begin.z() + lk;
                    ParticleBin& cell = data(ix, iy, iz);
                    if (cell.empty()) {
                        continue;
                    }
                    const int cell_id = domain.sind(ix, iy, iz);

                    // Walk backwards: a swapped survivor was already processed.
                    // Unvisited particles j < i keep their original (cell_id, j) key.
                    for (int i = static_cast<int>(cell.size()) - 1; i >= 0; --i) {
                        if (classifyAndRecord(cell.get(i), cell_id, i, ix, iy, iz)) {
                            cell.swap_and_pop(i);
                        }
                    }
                }
            }
        }
    }

    // Последовательная фаза: слияние поточных буферов и диагностики.
    timer::commonTimer timerEmitter("add particles");
    for (const ThreadBoundaryResult& local : thread_results) {
        for (const Particle& p : local.emitter.current_species_particles()) {
            particles.add_particle(p);
        }
        particles.step_state.merge_from(local.diag);
        // Страховка: в параллельной фазе условиям разрешена только эмиссия в
        // ТЕКУЩИЙ сорт (вызовы emit_to_species потерялись бы). Если условие
        // всё же записало в species_buffers_ (нарушение контракта), не
        // теряем частицы — переносим в общий эмиттер; flush_species в конце
        // шага разложит их по сортам.
        for (const auto& [name, buf] : local.emitter.other_species_particles()) {
            for (const EmittedParticle& e : buf) {
                emitter.emit_to_species(name, e.particle, e.birth_face);
            }
        }
    }

    // Вторичная эмиссия: собираем всех кандидатов и сортируем по каноническому
    // порядку ячеек, поэтому порядок эмиссии детерминирован независимо от числа
    // потоков и расписания.
    {
        RECORD_TIMER_NAMED("secondary emission");
        std::vector<EmissionCandidate> candidates;
        for (const ThreadBoundaryResult& local : thread_results) {
            candidates.insert(candidates.end(), local.candidates.begin(), local.candidates.end());
        }
        std::stable_sort(
            candidates.begin(), candidates.end(),
            [](const EmissionCandidate& a, const EmissionCandidate& b) { return a.order_key < b.order_key; });
        for (const EmissionCandidate& c : candidates) {
            for (SecondaryEmissionModel& m : emissions_[static_cast<size_t>(c.face)]) {
                m.emit(c.p, particles, all_species, emitter, domain);
            }
        }
    }
}

void BoundaryConditionHandler::flush_species(
    std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& all_species) {
    RECORD_TIMER;
    // добавить частицы в другие сорта по имени
    const auto& other = emitter.other_species_particles();

    for (const auto& kv : other) {
        const std::string& name = kv.first;
        if (all_species.count(name) == 0) {
            throw std::runtime_error("Species " + name + " not found when adding from emitter");
        }
        auto& target_species = all_species[name];
        for (const EmittedParticle& e : kv.second) {
            target_species->add_particle(e.particle);
        }
    }
    emitter.clear_other_species_buffers();
}

void BoundaryConditionHandler::validate_emissions(
    const std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& all_species) const {
    RECORD_TIMER;
    // Проверяем, что все сорта-продукты вторичной эмиссии существуют среди
    // зарегистрированных сортов частиц. Вызывается ПОСЛЕ инициализации всех
    // сортов и до основного цикла — бросать здесь безопасно (последовательный
    // код).
    std::string missing;
    for (size_t f = 0; f < emissions_.size(); ++f) {
        const auto face = static_cast<Face>(f);
        for (const SecondaryEmissionModel& m : emissions_[f]) {
            if (!all_species.count(m.product())) {
                missing +=
                    "  face " + std::to_string(static_cast<int>(face)) + ": product species \"" + m.product() + "\"\n";
            }
        }
    }
    if (!missing.empty()) {
        throw std::runtime_error(
            "\"second_emission\" references product species not defined in the particle configuration:\n" + missing);
    }
}
