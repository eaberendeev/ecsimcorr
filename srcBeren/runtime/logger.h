#pragma once

#ifndef LOGGER_H
#define LOGGER_H

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "runtime/mpi_comm.h"

// Logging is a serial-only facility: init/close and all messages are emitted
// from the orchestration level, never from inside an OpenMP parallel region.
// On multi-rank MPI runs, only rank 0 opens and writes beren3d.log / stdout.
namespace logger {

inline std::ofstream log_file;
inline int current_timestep = 0;

namespace detail {
inline void write(const std::string& prefix, const std::string& msg, bool flush) {
    if (!Mpi::is_root()) {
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
    if (!Mpi::is_root()) {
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
    if (!Mpi::is_root()) {
        return;
    }
    log_file.flush();
    log_file.close();
}

}   // namespace logger

#endif
