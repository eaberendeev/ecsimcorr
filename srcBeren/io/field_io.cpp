// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "io/field_io.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <source_location>
#include <stdexcept>

#include "utils/containers.h"
#include "utils/memory.h"

void flush_output(std::ofstream& file, const std::filesystem::path& filename) {
    file.flush();
    if (!file) {
        throw std::runtime_error("Cannot write " + filename.string());
    }
}

void close_output(std::ofstream& file, const std::filesystem::path& filename) {
    flush_output(file, filename);
    file.close();
    if (!file) {
        throw std::runtime_error("Cannot close " + filename.string());
    }
}

void write_field_to_file(const std::filesystem::path& dataName, const Field3d& field) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);

    std::ofstream file_bin(dataName, std::ios::out | std::ios::binary);
    const Vector3I sizes = field.sizes();
    const int size_x = sizes.x();
    const int size_y = sizes.y();
    const int size_z = sizes.z();

    file_bin.write((char*) &size_x, sizeof(size_x));
    file_bin.write((char*) &size_y, sizeof(size_y));
    file_bin.write((char*) &size_z, sizeof(size_z));

    const int64_t bytes = field.size() * sizeof(double);
    file_bin.write(reinterpret_cast<const char*>(field.data().data()), bytes);
    timer.flat.m = 3 * sizeof(int) + bytes;
    close_output(file_bin, dataName);
}

void read_field_from_file(const std::filesystem::path& dataName, Field3d& field) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);

    std::ifstream file_bin(dataName, std::ios::in | std::ios::binary);
    if (!file_bin.is_open()) {
        throw std::runtime_error("Cannot open " + dataName.string() + " for reading");
    }

    int size_x = 0;
    int size_y = 0;
    int size_z = 0;
    file_bin.read(reinterpret_cast<char*>(&size_x), sizeof(size_x));
    file_bin.read(reinterpret_cast<char*>(&size_y), sizeof(size_y));
    file_bin.read(reinterpret_cast<char*>(&size_z), sizeof(size_z));
    if (!file_bin) {
        throw std::runtime_error("Truncated recovery field header: " + dataName.string());
    }

    const Vector3I sizes = field.sizes();
    if (field.nd() <= 0 || size_x != sizes.x() || size_y != sizes.y() || size_z != sizes.z()) {
        throw std::runtime_error("Recovery field dimensions do not match: " + dataName.string());
    }

    // Each rank reads its own box, including the halo. Keep the live field
    // untouched until the entire box has been validated.
    const std::streampos header = file_bin.tellg();
    const int nd = field.nd();
    const int64_t bytes = int64_t(nd) * sizes.prod() * sizeof(double);
    file_bin.seekg(0, std::ios::end);
    if (file_bin.tellg() - header != bytes) {
        throw std::runtime_error("Wrong recovery field length: " + dataName.string());
    }

    Eigen::VectorXd values = Eigen::VectorXd::Zero(field.size());
    auto read_block = [&](int64_t source, int64_t dest, int64_t count) {
        file_bin.seekg(header + std::streamoff(source * sizeof(double)));
        file_bin.read(reinterpret_cast<char*>(values.data() + dest), count * sizeof(double));
        if (!file_bin) {
            throw std::runtime_error("Cannot read recovery field: " + dataName.string());
        }
        timer.flat.m += count * sizeof(double);
    };
    timer.flat.m = 3 * sizeof(int);
    if (!field.is_local()) {
        read_block(0, 0, field.size());
    } else {
        const Vector3I lo = field.storage_begin();
        const Vector3I hi = field.storage_end();
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                const int64_t row = int64_t(i) * sizes.y() + j;
                read_block((row * sizes.z() + lo.z()) * nd, field.local_flat_index(i, j, lo.z(), 0),
                           (hi.z() - lo.z()) * nd);
            }
        }
    }
    if (!values.allFinite()) {
        throw std::runtime_error("Non-finite recovery field value: " + dataName.string());
    }
    field.data() = std::move(values);
    file_bin.close();
}
