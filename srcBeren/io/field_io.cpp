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

    const int64_t bytes = field.capacity() * sizeof(double);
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

    // Validate the complete payload before replacing any live field values.
    const int64_t global_count = static_cast<int64_t>(field.nd()) * sizes.prod();
    SmartPtr<double> data3d(global_count);
    const int64_t bytes = global_count * static_cast<int64_t>(sizeof(double));
    file_bin.read(reinterpret_cast<char*>(data3d.get()), bytes);
    timer.flat.m = 3 * sizeof(int) + bytes;
    if (!file_bin) {
        throw std::runtime_error("Truncated recovery field payload: " + dataName.string());
    }
    if (file_bin.peek() != std::ifstream::traits_type::eof()) {
        throw std::runtime_error("Trailing data in recovery field: " + dataName.string());
    }
    for (int64_t i = 0; i < data3d.size; ++i) {
        if (!std::isfinite(data3d[i])) {
            throw std::runtime_error("Non-finite recovery field value: " + dataName.string());
        }
    }

    if (!field.is_local()) {
        std::copy_n(data3d.get(), data3d.size, field.data().data());
    } else {
        field.setZero();
        const Vector3I b = field.storage_begin();
        const Vector3I e = field.storage_end();
        const int nd = field.nd();
        const int ny = sizes.y();
        const int nz = sizes.z();
        const int zlen = (e.z() - b.z()) * nd;
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                const int64_t src_off = static_cast<int64_t>(nd) * ((static_cast<int64_t>(i) * ny + j) * nz + b.z());
                const int dst_off = field.local_flat_index(i, j, b.z(), 0);
                std::copy_n(data3d.get() + src_off, zlen, field.data().data() + dst_off);
            }
        }
    }
    file_bin.close();
}
