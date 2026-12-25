#pragma once

#ifndef LOGGER_H
#define LOGGER_H

#ifdef BEREN_USE_MPI
#include <mpi.h>
#endif

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

// Logging is a serial-only facility: init/close and all messages are emitted
// from the orchestration level, never from inside an OpenMP parallel region.
// On multi-rank MPI runs, only rank 0 opens and writes beren3d.log / stdout.
namespace logger {

inline std::ofstream log_file;
inline int current_timestep = 0;

namespace detail {
inline bool is_root() {
#ifdef BEREN_USE_MPI
    int init = 0;
    MPI_Initialized(&init);
    if (init != 0) {
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        return rank == 0;
    }
#endif
    return true;
}

inline void write(const std::string& prefix, const std::string& msg, bool flush) {
    if (!is_root()) {
        return;
    }
    const std::string step = current_timestep > 0 ? "[" + std::to_string(current_timestep) + "] " : "";
    log_file << step << prefix << msg << "\n";
    if (flush) {
        log_file.flush();
    }
    std::cout << step << prefix << msg << "\n";
    if (flush) {
        std::cout.flush();
    }
}
}   // namespace detail

inline void init(const std::string& path = "beren3d.log") {
    if (!detail::is_root()) {
        return;
    }
    log_file.open(path);
    log_file << "=== beren3d log ===\n\n";
}

inline void set_timestep(int ts) {
    current_timestep = ts;
}

inline void info(const std::string& msg) {
    detail::write("", msg, /*flush=*/false);
}

inline void warn(const std::string& msg) {
    detail::write("WARN: ", msg, /*flush=*/true);
}

inline void error(const std::string& msg) {
    detail::write("ERROR: ", msg, /*flush=*/true);
}

inline void close() {
    if (!detail::is_root()) {
        return;
    }
    log_file.flush();
    log_file.close();
}

}   // namespace logger

#endif
