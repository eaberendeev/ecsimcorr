// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation.h"

#include <array>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>

#include "config/boundary_config.h"
#include "config/collision_config.h"
#include "config/domain_config.h"
#include "config/json_settings.h"
#include "config/particle_config.h"
#include "diagnostics/Diagnostic.h"
#include "fields/Coil.h"
#include "fields/Damping.h"
#include "grid/domain.h"
#include "io/field_io.h"
#include "io/recovery.h"
#include "io/text_input.h"
#include "particles/particle_array.h"
#include "runtime/env_options.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/simulation_ecsim.h"
#include "simulation/ecsim_corr/simulation_ecsim_corr.h"
#include "simulation/symplectic/simulation_symplectic.h"
#include "utils/containers.h"
#include "utils/util.h"

Simulation::Simulation(const nlohmann::json& s_config, const nlohmann::json& p_config, int argc, char** argv)
    : system_config(s_config), particles_config(p_config) {
    (void) argv[argc - 1];
}

Simulation::Simulation() = default;

Simulation::~Simulation() = default;

namespace {
// Compare only options that change the sequence of MPI operations. Each rank
// keeps its own launch settings, including any local environment overrides.
void check_collective_options(const nlohmann::json& config) {
    if (Mpi::num_procs() == 1) {
        return;
    }
    const bool ecsim = config.at("Scheme") == "ecsim" || config.at("Scheme") == "ecsim_corr";
    const bool mixed = ecsim && envOptions::useMixedPrecisionEnv().value_or(config.value("MixedPrecision", true));
    const bool stats = config.contains("Collisions") && envOptions::getenvParsed<bool>("COLLISION_STATS", false);
    std::array minimum{int(mixed),
                       int(stats),
#ifdef USE_TIMERS
                       envOptions::timerStartStep(),
                       envOptions::timerEndStep(),
                       envOptions::timeredSimSteps(),
                       envOptions::timerPeriodSteps(),
                       envOptions::timerPeriodLength()
#endif
    };
    std::array maximum = minimum;
    Mpi::allreduce(minimum.data(), minimum.size(), Mpi::Op::Min);
    Mpi::allreduce(maximum.data(), maximum.size(), Mpi::Op::Max);
    if (minimum != maximum) {
        throw std::runtime_error("MPI ranks disagree on solver precision, COLLISION_STATS or profiling schedule");
    }
}
}   // namespace

void Simulation::init() {
    timer::profiling_enabled = true;
    RECORD_TIMER;
    check_collective_options(system_config);
    dt_ = get_checked<double>(system_config, "Dt");
    domain = domain_from_config(system_config);
    bc_handler = boundary_conditions_from_config(system_config, domain);

    if (get_checked<double>(system_config, "StartFromTime") > 0) {
        recovery_manifest_ = read_recovery_manifest(get_checked<int>(system_config, "StartTimeStep"), particles_config);
    }
    init_fields();
    init_particles(particles_config);
    // Проверка сортов-продуктов secondary_emission после того, как созданы все
    // сорта частиц (опечатка в "product" должна упасть с понятным сообщением
    // до основного цикла; здесь последовательный код — бросать можно).
    bc_handler.validate_emissions(species);

    const double n0 = get_checked<double>(system_config, "n0");
    collision_manager = collisions_from_config(system_config, n0);

    logger::init();
    g_verbose_step = system_config.value("VerboseStep", false);
    if (g_verbose_step) {
        logger::info("VerboseStep enabled");
    }

    Mpi::cout_master << "Simulation initialized\n";
}

namespace {
// Step belongs to the inclusive profiling window and, when sampling is periodic,
// to the first TIMER_PERIOD_LENGTH steps of its period.
bool in_profiling_window(int timestep) {
    if (timestep < envOptions::timerStartStep() || timestep > envOptions::timerEndStep()) {
        return false;
    }
    const int period = envOptions::timerPeriodSteps();
    return period <= 0 || (timestep - 1) % period < envOptions::timerPeriodLength();
}
}   // namespace

void Simulation::calculate() {
    const int startTimeStep = get_checked<int>(system_config, "StartTimeStep");
    const int lastTimestep = get_checked<int>(system_config, "LastTimestep");

    {
        const std::string scheme = get_checked<std::string>(system_config, "Scheme");
        Mpi::cout_master << "\n=== beren3d ===\n";
        Mpi::cout_master << "Scheme: " << scheme << "\n";
        Mpi::cout_master << "Grid:  " << get_checked<int>(system_config, "NumCellsX") << "x"
                         << get_checked<int>(system_config, "NumCellsY") << "x"
                         << get_checked<int>(system_config, "NumCellsZ")
                         << "  dx=" << get_checked<double>(system_config, "Dx") << "  dt=" << dt_ << "\n";
        Mpi::cout_master << "Steps: " << startTimeStep + 1 << ".." << lastTimestep << "\n";
        if (scheme == "ecsim" || scheme == "ecsim_corr") {
            const std::optional<bool> env_mixed = envOptions::useMixedPrecisionEnv();
            const bool mixed = env_mixed.value_or(system_config.value("MixedPrecision", true));
            const char* source = env_mixed.has_value()                      ? "env USE_MIXED_PRECISION"
                                 : system_config.contains("MixedPrecision") ? "system_config"
                                                                            : "default";
            Mpi::cout_master << "Solver precision: " << (mixed ? "mixed (FP32 refinement + FP64)" : "double (FP64)")
                             << " [" << source << "]\n";
        }

        if (collision_manager.enabled()) {
            Mpi::cout_master << "Collisions: enabled\n";
        }
        Mpi::cout_master << "\n";
    }

    timer::resetGlobalStart();

    const int timeredSimSteps = envOptions::timeredSimSteps();
    const int timerStartStep = envOptions::timerStartStep();
    const int timerEndStep = envOptions::timerEndStep();
    const bool periodicProfile = envOptions::timerPeriodSteps() > 0;
    timer::profiling_enabled = timerStartStep <= 0 && timerEndStep >= 0;
    if (!timer::profiling_enabled) {
        timer::clearFullProfile();
    }
    make_diagnostic(0);
    // The timer tree collects one profiled group: it restarts at the first step of the
    // group and is printed at its last step, together with the trace of the group.
    bool treeCollecting = false;
    for (int timestep = startTimeStep + 1; timestep <= lastTimestep; ++timestep) {
        const bool inTimerWindow = in_profiling_window(timestep);
        timer::profiling_enabled = inTimerWindow;
        if (inTimerWindow && !treeCollecting) {
            timer::clearTree();
            treeCollecting = true;
        }
        // Production wall time includes preparation, physics and diagnostic I/O.
        // Detailed profile serialization and the timing log message are excluded.
        const auto step_start = std::chrono::steady_clock::now();
        logger::set_timestep(timestep);
        timer::commonTimer timerSimLoop("sim loop", timestep);

        prepare_step(timestep);
        make_step(timestep);

        if (collision_manager.enabled()) {
            collision_step(timestep);
        }

        make_diagnostic(timestep);
        double wall_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - step_start).count();
        Mpi::allreduce(wall_seconds, Mpi::Op::Max);
        if (Mpi::is_root()) {
            LOG_STEP("Step wall time: " << std::setprecision(17) << wall_seconds << " s");
        }

        timerSimLoop.finish();
        const bool groupEnds =
            inTimerWindow &&
            (timestep == lastTimestep ||
             (periodicProfile ? !in_profiling_window(timestep + 1)
                              : timestep == timerEndStep || (timeredSimSteps > 0 && timestep % timeredSimSteps == 0)));
        if (groupEnds) {
            const std::string suffix = Mpi::num_procs() > 1 ? "_proc_" + std::to_string(Mpi::proc_rank()) : "";
            std::ofstream tree("profile_tree_" + std::to_string(timestep) + suffix + ".txt");
            timer::printTreeProfile(tree);
            treeCollecting = false;
        }
        if (!inTimerWindow) {
            // Disabled timer constructors skip clocks and event collection outside the window.
            timer::clearFullProfile();
        } else if (timeredSimSteps == 0 && !periodicProfile) {
            timer::commonTimer timerWriteProfile("writing profile");
            timer::writeFullProfile("profile.json");
            timerWriteProfile.finish();
        } else if (groupEnds) {
            timer::commonTimer timerWriteProfile("writing profile");
            timer::writeFullProfile("profile_it_" + std::to_string(timestep) + ".json");
            timerWriteProfile.finish();
            timer::clearFullProfile();
        }
    }
}

void Simulation::finalize() {
    logger::close();
}

void Simulation::init_particles(const nlohmann::json& j) {
    RECORD_TIMER;
    if (!j.contains("particles") || !j["particles"].is_array()) {
        throw std::runtime_error("mixture requires particles[]");
    }

    for (const nlohmann::json& config : j["particles"]) {
        std::unique_ptr<ParticlesArray> sp = make_particles_array(config);
        ParticleSources sources = particle_sources_from_config(config, sp->parameters(), domain);
        const std::string name = sp->name();
        if (name.empty()) {
            throw std::runtime_error("Particle species must have non-empty Name");
        }
        if (species.count(name)) {
            throw std::runtime_error("Duplicate particle species name: " + name);
        }
        particle_sources.emplace(name, std::move(sources));
        species.emplace(name, std::move(sp));
    }

    ordered_species.clear();
    ordered_species.reserve(species.size());
    for (Species::value_type& kv : species) {
        ordered_species.push_back(kv.second.get());
    }
    std::sort(ordered_species.begin(), ordered_species.end(),
              [](const ParticlesArray* a, const ParticlesArray* b) { return a->name() < b->name(); });

    charged_species.clear();
    charged_species.reserve(ordered_species.size());
    for (ParticlesArray* sp : ordered_species) {
        if (!sp->is_neutral()) {
            charged_species.push_back(sp);
        }
    }

    const double reservation = get_checked<double>(system_config, "k_particles_reservation");
    const bool restart = get_checked<double>(system_config, "StartFromTime") > 0;
    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        // One allocation event per bin can exhaust the thread's trace before step one.
        const timer::ProfilingPause pause;
        if (reservation > 0) {
            const int count = static_cast<int>(reservation * sp.particles_per_cell());
            CellArray<ParticleBin>& cells = sp.cells();
            for (int64_t k = 0; k < cells.local_size(); ++k) {
                cells.data()[k].reserve(count);
            }
        }
        if (restart) {
            read_particles_from_recovery(sp);
            Mpi::cout_master << "  Loaded " << sp.name() << " from recovery\n";
        } else {
            double init_energy = distribute_initial_particles(sp, particle_sources.at(sp.name()).initial, domain,
                                                              system_config.value("co_locate_species", true));
            Mpi::cout_master << "  " << sp.name() << " distributed, E_kin=" << init_energy << "\n";
        }
        sp.step_state.kinetic_energy_before_step = sp.get_kinetic_energy();
    }
}

void Simulation::advance_neutral_particles(double dt) {
    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        if (!sp.is_neutral()) {
            continue;
        }
        sp.move(dt);
        bc_handler.apply_to_particles(sp, species, domain);
        sp.update_cells(domain);
    }
}

void Simulation::collect_current(Field3d& J) {
    RECORD_TIMER;
    J.setZero();
    for (const Species::value_type& kv : species) {
        const ParticlesArray& sp = *kv.second;
        if (!sp.is_neutral()) {
            J.data() += sp.currentOnGrid.data();
        }
    }
}

std::unique_ptr<Simulation> build_simulation(const nlohmann::json& system_config,
                                             const nlohmann::json& particles_config, int argc, char** argv) {
    RECORD_TIMER;
    const std::string scheme_name = get_checked<std::string>(system_config, "Scheme");

    std::unique_ptr<Simulation> simulation = nullptr;

    if (scheme_name == "ecsim") {
        simulation = std::make_unique<SimulationEcsim>(system_config, particles_config, argc, argv);
    } else if (scheme_name == "ecsim_corr") {
        simulation = std::make_unique<SimulationEcsimCorr>(system_config, particles_config, argc, argv);
    } else if (scheme_name == "symplectic") {
        simulation = std::make_unique<SimulationSymplectic>(system_config, particles_config, argc, argv);
    } else {
        std::cout << "Scheme " << scheme_name << " is not supported\n";
        exit(-1);
    }
    return simulation;
}

void Simulation::collision_step([[maybe_unused]] const int timestep) {
    RECORD_TIMER;

    collision_manager.apply(species, dt_);
}
