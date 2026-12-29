// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>

#include "runtime/mpi_comm.h"
#include "simulation/simulation.h"

// Main function simply hands off control to the Simulation class
int main(int argc, char** argv) {
    Mpi::Session mpi_session(&argc, &argv);

    try {
        std::ifstream system_config_file("system_config.json");
        std::ifstream particles_config_file("particles_config.json");

        if (!system_config_file.is_open() || !particles_config_file.is_open()) {
            throw std::runtime_error("Cannot open JSON file: system_config.json / particles_config.json");
        }

        nlohmann::json system_config;
        nlohmann::json particles_config;
        system_config_file >> system_config;
        particles_config_file >> particles_config;

        std::unique_ptr<Simulation> simulation = build_simulation(system_config, particles_config, argc, argv);
        simulation->init();
        simulation->calculate();
        simulation->finalize();
    } catch (const std::exception& e) {
        std::cerr << "[rank " << Mpi::proc_rank() << "] Fatal error: " << e.what() << std::endl;
        std::cerr.flush();
        // Exit without calling collective MPI_Finalize so mpirun terminates peers
        // immediately if only a subset of ranks failed.
        if (Mpi::num_procs() > 1) {
            std::_Exit(1);
        }
        return 1;
    } catch (...) {
        std::cerr << "[rank " << Mpi::proc_rank() << "] Fatal unknown exception" << std::endl;
        std::cerr.flush();
        if (Mpi::num_procs() > 1) {
            std::_Exit(1);
        }
        return 1;
    }

    return 0;
}
