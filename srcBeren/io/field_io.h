// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#pragma once

#ifndef OUTPUT_UTIL_H_
#define OUTPUT_UTIL_H_

#include <filesystem>
#include <iosfwd>

#include "utils/containers.h"

// Flush buffered data and report write/close failures with the output filename.
void flush_output(std::ofstream& file, const std::filesystem::path& filename);
void close_output(std::ofstream& file, const std::filesystem::path& filename);

void write_field_to_file(const std::filesystem::path& dataName, const Field3d& field);
void read_field_from_file(const std::filesystem::path& dataName, Field3d& field);

#endif
