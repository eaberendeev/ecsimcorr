#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>

#include "config/boundary_config.h"
#include "coupling/moments.h"
#include "diagnostic_output_validation.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "io/field_io.h"
#include "test_case.h"
#include "utils/util.h"

namespace fs = std::filesystem;

namespace {
using check::require;

enum class OutputMode { Snapshots, Disabled, Averages, Both, ZeroAverageWindow };

const char* mode_name(OutputMode mode) {
    switch (mode) {
        case OutputMode::Snapshots:
            return "snapshots";
        case OutputMode::Disabled:
            return "disabled";
        case OutputMode::Averages:
            return "averages";
        case OutputMode::Both:
            return "snapshots_and_averages";
        case OutputMode::ZeroAverageWindow:
            return "zero_average_window";
    }
    throw std::runtime_error("unknown output mode");
}

// File name part of the z plane through physical node z: planes are named by storage index.
std::string plane_z(int z) {
    return "_PlaneZ_" + to_string(z + GHOST_CELLS, 3);
}

std::vector<float> read_plane(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    require(input.is_open(), "missing plane: " + path.string());
    float width = 0, height = 0;
    input.read(reinterpret_cast<char*>(&width), sizeof(float));
    input.read(reinterpret_cast<char*>(&height), sizeof(float));
    std::vector<float> result;
    float value;
    while (input.read(reinterpret_cast<char*>(&value), sizeof(float))) {
        result.push_back(value);
    }
    const int side = 4 + 2 * GHOST_CELLS + 1;
    require(width == side && height == side, "wrong plane dimensions");
    require(input.gcount() == 0 && result.size() == size_t(3 * side * side), "truncated or oversized plane payload");
    return result;
}

void check_scaled(const fs::path& path, const std::vector<float>& reference, double factor) {
    const auto actual = read_plane(path);
    require(actual.size() == reference.size(), "plane shape changed");
    for (size_t i = 0; i < actual.size(); ++i) {
        require(std::isfinite(actual[i]) &&
                    std::abs(actual[i] - factor * reference[i]) < 1e-5 * (1 + std::abs(factor * reference[i])),
                "wrong mean: " + path.string());
    }
}

void verify_output_files_and_window_means(const std::string& type, OutputMode mode, const fs::path& root) {
    const bool ordinary = mode == OutputMode::Snapshots || mode == OutputMode::Both;
    const bool averaged = mode == OutputMode::Averages || mode == OutputMode::Both;
    const fs::path work = root / (type + "_" + mode_name(mode));
    fs::create_directory(work);
    fs::current_path(work);
    Domain domain;
    BoundaryConditionHandler boundaries;
    domain.init(Vector3I(4, 4, 4), Vector3R(1, 1, 1));
    Species species;
    auto cfg = nlohmann::json::parse(
        R"({"Name":"Electrons","Charge":-1,"Mass":1,"Density":1,"NumPartPerCell":1,"distribution":[]})");
    species.emplace("Electrons", std::make_unique<ParticlesArray>(cfg, domain));
    auto& sp = *species.at("Electrons");
    sp.add_particle(Particle(Vector3R(2.3, 2.4, 3), Vector3R(1, 2, 3)));
    Diagnostics diagnostic(species);
    Field3d field(domain.size(), 3), zero(domain.size(), 3);
    zero.setZero();
    auto output_cfg = nlohmann::json::parse(R"({"fields":["En"],"species":["Electrons"],"planes":{"z":[3]}})");
    output_cfg["type"] = type;
    if (ordinary) {
        output_cfg["interval"] = 2;
    }
    if (averaged) {
        output_cfg["average_steps"] = 2;
    }
    if (mode == OutputMode::ZeroAverageWindow) {
        output_cfg["average_steps"] = 0;
    }
    auto outputs = OutputFactory::create({{"outputs", nlohmann::json::array({output_cfg})}}, domain, species,
                                         {{"Dt", 1.0}}, field, zero, zero, zero);
    // Samples 1,3,5: the full two-sample mean is 2, the residual mean is 5.
    // Particle counts 1,3,5 scale both density and raw second moments.
    for (int step = 0; step < 3; ++step) {
        const double value = 2 * step + 1;
        field.data().setConstant(value);
        if (step > 0) {
            for (int n = 0; n < 2; ++n) {
                sp.add_particle(Particle(Vector3R(2.3, 2.4, 3), Vector3R(1, 2, 3)));
            }
        }
        sp.currentOnGrid.data().setConstant(value);
        const Field3d field_before = field, current_before = sp.currentOnGrid;
        const auto values_before = diagnostic.values;
        const double kinetic_before = sp.get_kinetic_energy();
        const int count_before = sp.get_total_num_of_particles();
        const Diagnostics& measured = diagnostic;
        write_diagnostics(step, measured, {domain, species, field, zero, zero, zero, boundaries}, outputs);
        check::near((field - field_before).norm(), 0, 0, "output changed the electric field");
        check::near((sp.currentOnGrid - current_before).norm(), 0, 0, "output changed the deposited current");
        check::near(sp.get_kinetic_energy(), kinetic_before, 0, "output changed particle kinetic energy");
        require(sp.get_total_num_of_particles() == count_before, "output changed the particle count");
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& particle : sp(cell)) {
                for (int axis = 0; axis < 3; ++axis) {
                    check::near(particle.coord[axis], Vector3R(2.3, 2.4, 3)[axis], 0, "output moved a particle");
                    check::near(particle.velocity[axis], Vector3R(1, 2, 3)[axis], 0,
                                "output changed a particle velocity");
                }
            }
        }
        require(diagnostic.values == values_before, "output changed measured diagnostic values");
    }
    outputs.front()->finalize();
    outputs.front()->finalize();
    std::vector<fs::path> files;
    for (const auto& entry : fs::recursive_directory_iterator(work)) {
        if (entry.is_regular_file()) {
            files.push_back(entry.path());
        }
    }
    const int components = type == "pressure_2d" ? 6 : 1;
    require(files.size() == static_cast<size_t>(components * (2 * ordinary + 2 * averaged)),
            type + ": unexpected files in mode " + mode_name(mode));
    for (const auto& file : files) {
        const auto name = file.filename().string();
        require((name.find("_avg") != std::string::npos) ? averaged : ordinary, "unrequested output");
        const auto split = name.find("_Plane");
        const std::string basename = name.substr(0, split);
        const fs::path reference_dir =
            root / (type + "_" + mode_name(OutputMode::Snapshots)) / fs::relative(file.parent_path(), work);
        const auto reference = read_plane(reference_dir / (basename + plane_z(3) + "_0000"));
        const double factor = name.ends_with("avg0000") ? 2.0 : name.ends_with("0001") ? 5.0 : 1.0;
        check_scaled(file, reference, factor);
        if (type == "pressure_2d" && basename == "Pzz") {
            bool nonzero = false;
            for (float value : reference) {
                nonzero |= value > 0;
            }
            require(nonzero, "pressure test must contain nonzero moment");
        }
    }
}

void absent_output_list_disables_outputs(const fs::path& root) {
    const auto work = root / "outputs_disabled";
    fs::create_directory(work);
    fs::current_path(work);
    Domain domain;
    BoundaryConditionHandler boundaries;
    Species species;
    Field3d field;
    Diagnostics diagnostic(species);
    require(fs::is_empty(work), "constructing diagnostic values must not create output directories");
    require(OutputFactory::create(nlohmann::json::object(), domain, species, {{"Dt", 1}}, field, field, field, field)
                .empty(),
            "absent outputs should disable diagnostics");
    require(OutputFactory::create({{"outputs", nlohmann::json::array()}}, domain, species, {{"Dt", 1}}, field, field,
                                  field, field)
                .empty(),
            "empty outputs should disable diagnostics");
    require(fs::is_empty(work), "disabled outputs must not create files or directories");
}

void tables_and_console_preserve_prepared_values(const fs::path& root) {
    const auto work = root / "tables_and_console";
    fs::create_directory(work);
    fs::current_path(work);
    Domain domain;
    BoundaryConditionHandler boundaries;
    Species species;
    Diagnostics diagnostic(species);
    // A particle count of a large run must survive the table exactly.
    diagnostic.addValue("known", 405296337.0);
    diagnostic.addBoundary("lost", 0.75);
    // Missing values retain the legacy zero in the files; reading must not
    // insert them or the console's optional energy fields into the measurement.
    diagnostic.valueOrder.push_back("missing");
    diagnostic.boundaryOrder.push_back("missing_boundary");
    const auto values = diagnostic.values;
    const auto energy_columns = diagnostic.valueOrder, boundary_columns = diagnostic.boundaryOrder;
    Field3d field;
    const auto settings = nlohmann::json::parse(
        R"({"outputs":[{"type":"energy_balance"},{"type":"boundary_stats"},{"type":"console_summary"}]})");
    auto outputs = OutputFactory::create(settings, domain, species, {{"Dt", 0.5}}, field, field, field, field);
    const Diagnostics& measured = diagnostic;
    for (int step : {0, 1}) {
        write_diagnostics(step, measured, {domain, species, field, field, field, field, boundaries}, outputs);
    }
    for (auto& output : outputs) {
        output->finalize();
        output->finalize();
    }
    require(diagnostic.values == values, "table/console output changed the diagnostic values");
    require(diagnostic.valueOrder == energy_columns && diagnostic.boundaryOrder == boundary_columns,
            "table/console output changed the column schema");
    for (const std::string filename : {"energy.txt", "boundary.txt"}) {
        std::ifstream input(filename);
        std::string header;
        std::getline(input, header);
        require(header == (filename == "energy.txt" ? "Step Time known missing " : "Step Time lost missing_boundary "),
                "table header or column order changed");
        for (int step : {0, 1}) {
            int row_step = -1;
            double time = -1, known = -1, missing = -1;
            require(bool(input >> row_step >> time >> known >> missing), "table row missing");
            require(row_step == step, "table step column");
            check::near(time, step * 0.5, 0, "table time normalization");
            check::near(known, filename == "energy.txt" ? 405296337.0 : 0.75, 0, "prepared table value");
            check::near(missing, 0, 0, "legacy missing table value");
        }
        input >> std::ws;
        require(input.peek() == std::char_traits<char>::eof(), "extra table rows or values");
    }
}

void configured_dumps_preserve_values_and_cadence(const fs::path& root) {
    const auto work = root / "scheduled_dumps";
    fs::create_directory(work);
    fs::current_path(work);
    Domain domain;
    BoundaryConditionHandler boundaries;
    domain.init(Vector3I(4, 4, 4), Vector3R(1, 1, 1));
    Species species;
    const auto config = nlohmann::json::parse(
        R"({"Name":"Electrons","Charge":-1,"Mass":1,"Density":1,"NumPartPerCell":1,"distribution":[]})");
    species.emplace("Electrons", std::make_unique<ParticlesArray>(config, domain));
    auto gas_config = config;
    gas_config["Name"] = "Gas";
    gas_config["Charge"] = 0;
    species.emplace("Gas", std::make_unique<ParticlesArray>(gas_config, domain));
    species.at("Gas")->add_particle(Particle(Vector3R(2, 2, 2), Vector3R(0, 0, 0)));
    species.at("Gas")->currentOnGrid.data().setConstant(11);
    auto& electrons = *species.at("Electrons");
    electrons.add_particle(Particle(Vector3R(2.3, 2.4, 2), Vector3R(1, 2, 3)));
    const auto expected_density = measure_density(electrons, domain, boundaries, ShapeType::Linear);
    electrons.currentOnGrid.data().setConstant(0.75);
    Diagnostics diagnostic(species);
    Field3d en(domain.size(), 3), bn(domain.size(), 3), external_e(domain.size(), 3), external_b(domain.size(), 3);
    en.data().setConstant(2);
    bn.data().setConstant(3);
    external_e.data().setConstant(4);
    external_b.data().setConstant(5);
    const auto settings = nlohmann::json::parse(R"({"outputs":[
        {"type":"fields_2d","planes":{"z":[2]},"interval":2},
        {"type":"fields_2d","fields":["En","Bn","E_ex","B_init"],"planes":{"z":[2]},"interval":2},
        {"type":"fields_3d","fields":["E","B","En","Bn","E_ex"],"timesteps":[2]},
        {"type":"full3d_all","timesteps":[2]},
        {"type":"charge_density_2d","planes":{"z":[2]},"interval":2},
        {"type":"total_current_2d","planes":{"z":[2]},"interval":2},
        {"type":"energy_spectrum","species":["Electrons"],"interval":2},
        {"type":"recovery","interval":2},
        {"type":"probes","points":[[2,2,2]],"species":["Electrons"],"interval":2}
    ]})");
    auto outputs = OutputFactory::create(settings, domain, species, {{"Dt", 1}}, en, bn, external_e, external_b);
    write_diagnostics(1, diagnostic, {domain, species, en, bn, external_e, external_b, boundaries}, outputs);
    // Probe preparation opens an empty file; no output may write a sample at step 1.
    for (const auto& entry : fs::recursive_directory_iterator(work)) {
        if (entry.is_regular_file()) {
            require(fs::file_size(entry.path()) == 0, "dump ignored its configured cadence");
        }
    }
    write_diagnostics(2, diagnostic, {domain, species, en, bn, external_e, external_b, boundaries}, outputs);
    for (auto& output : outputs) {
        output->finalize();
        output->finalize();
    }

    const auto verify_dump = [&](const std::string& path, const Field3d& expected) {
        Field3d actual(expected.sizes(), expected.nd());
        read_field_from_file(path, actual);
        check::near((actual - expected).norm(), 0, 0, "wrong field in " + path);
    };
    const Field3d total_e = en + external_e, total_b = bn + external_b;
    verify_dump("Fields/Diag3D/FieldE_2.3d", total_e);
    verify_dump("Fields/Diag3D/FieldB_2.3d", total_b);
    verify_dump("Fields/Diag3D/FieldEn_2.3d", en);
    verify_dump("Fields/Diag3D/FieldBn_2.3d", bn);
    verify_dump("Fields/Diag3D/FieldE_external_2.3d", external_e);
    verify_dump("Full3D/Fields/E_2.3d", total_e);
    verify_dump("Full3D/Fields/B_2.3d", total_b);
    verify_dump("Full3D/Fields/En_2.3d", en);
    verify_dump("Full3D/Fields/Bn_2.3d", bn);
    verify_dump("Full3D/Fields/E_ex_2.3d", external_e);
    verify_dump("Full3D/Fields/B_init_2.3d", external_b);
    verify_dump("Full3D/Particles/Electrons/Density_2.3d", expected_density);
    verify_dump("Full3D/Particles/Electrons/Current_2.3d", electrons.currentOnGrid);
    verify_dump("Recovery/Fields/FieldE.backup", en);
    verify_dump("Recovery/Fields/FieldB.backup", bn);
    std::ifstream particles("Recovery/Particles/Electrons.backup", std::ios::binary);
    std::string particle_header;
    std::getline(particles, particle_header);
    require(particle_header == "Beren3D particles 1 " + std::to_string(sizeof(Particle)) + " Electrons",
            "particle file format");
    int64_t count = 0;
    Particle stored;
    particles.read(reinterpret_cast<char*>(&count), sizeof(count));
    particles.read(reinterpret_cast<char*>(&stored), sizeof(stored));
    require(bool(particles) && count == 1, "recovery must contain the initial particle");
    for (int axis = 0; axis < 3; ++axis) {
        check::near(stored.coord[axis], Vector3R(2.3, 2.4, 2)[axis], 0, "recovery particle position");
        check::near(stored.velocity[axis], Vector3R(1, 2, 3)[axis], 0, "recovery particle velocity");
    }

    for (float value : read_plane("Fields/Diag2D/FieldE" + plane_z(2) + "_0001")) {
        check::near(value, 6, 0, "default E slice includes the external field");
    }
    for (float value : read_plane("Fields/Diag2D/FieldB" + plane_z(2) + "_0001")) {
        check::near(value, 8, 0, "default B slice includes the prescribed field");
    }
    for (const auto& [name, expected] : std::vector<std::pair<std::string, double>>{
             {"FieldEn", 2}, {"FieldBn", 3}, {"FieldE_external", 4}, {"FieldBInit", 5}}) {
        for (float value : read_plane("Fields/Diag2D/" + name + plane_z(2) + "_0001")) {
            check::near(value, expected, 0, "selected field slice");
        }
    }
    const auto charge = read_plane("Fields/Diag2D/ChargeDensity" + plane_z(2) + "_0001");
    const auto current = read_plane("Fields/Diag2D/TotalCurrent" + plane_z(2) + "_0001");
    const size_t area = charge.size() / 3;
    for (size_t i = 0; i < charge.size(); ++i) {
        check::near(charge[i],
                    i < area ? static_cast<float>(expected_density(int(i / domain.size().y()),
                                                                   int(i % domain.size().y()), 2 + GHOST_CELLS, 0))
                             : 0,
                    0, "total charge slice and zero unused components");
        check::near(current[i], 0.75, 0, "total current slice");
    }
    std::ifstream probes("Probes/probes.txt");
    std::string header;
    std::getline(probes, header);
    double value = 0;
    const std::vector<double> expected_probe{2, 2, 2, 2, 6, 6, 6, 8, 8, 8, 2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5, -0.42};
    for (double expected : expected_probe) {
        require(bool(probes >> value), "missing probe value");
        check::near(value, expected, 1e-12, "uniform fields and density at the probe point");
    }
    probes >> std::ws;
    require(probes.peek() == std::char_traits<char>::eof(), "unexpected probe sample");

    std::ifstream spectrum("Particles/Electrons/energy_spectrum_000002.txt");
    double energy = 0, bin_count = 0, total_count = 0;
    int bins = 0;
    while (spectrum >> energy >> bin_count) {
        require(std::isfinite(energy) && std::isfinite(bin_count), "nonfinite energy spectrum");
        if (bin_count > 0) {
            check::near(energy, 7, 2e-4, "particle energy in occupied spectrum bin");
        }
        total_count += bin_count;
        ++bins;
    }
    check::near(total_count, 1, 0, "spectrum must count the initial particle once");
    require(bins == 1000, "spectrum bin count changed");
    check::near(electrons.get_kinetic_energy(), 7, 0, "scheduled dumps changed particle energy");
}

void probes_reproduce_affine_yee_fields(const fs::path& root) {
    const auto work = root / "affine_probes";
    fs::create_directory(work);
    fs::current_path(work);
    Domain domain;
    BoundaryConditionHandler boundaries;
    domain.init(Vector3I(4, 4, 4), Vector3R(0.5, 1, 2));
    Species species;
    Diagnostics measured(species);
    Field3d en(domain.size(), 3), bn(domain.size(), 3), external_e(domain.size(), 3), external_b(domain.size(), 3);
    const auto value = [](const Vector3R& point, int component, int field) {
        return 0.125 * (field + 1) + 0.2 * (component + 1) * point.x() - 0.15 * (field + 1) * point.y() +
               0.07 * (component + field + 1) * point.z();
    };
    const std::array<Field3d*, 4> fields{&en, &bn, &external_e, &external_b};
    for (int f = 0; f < 4; ++f) {
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        const auto type = f % 2 == 0 ? FieldType::ELECTRIC : FieldType::MAGNETIC;
                        (*fields[f])(i, j, k, d) = value(domain.storage_node_position(i, j, k, type, d), d, f);
                    }
                }
            }
        }
    }
    const auto settings = nlohmann::json::parse(R"({"outputs":[{"type":"probes",
        "points":[[0.65,1.35,2.8],[1.55,2.7,5.8],[0,0,0],[2,4,8]]}]})");
    auto outputs = OutputFactory::create(settings, domain, species, {{"Dt", 1}}, en, bn, external_e, external_b);
    write_diagnostics(0, measured, {domain, species, en, bn, external_e, external_b, boundaries}, outputs);
    outputs.front()->finalize();
    std::ifstream file("Probes/probes.txt");
    std::string header;
    std::getline(file, header);
    for (const Vector3R point :
         {Vector3R(0.65, 1.35, 2.8), Vector3R(1.55, 2.7, 5.8), Vector3R(0, 0, 0), Vector3R(2, 4, 8)}) {
        double actual = 0;
        require(bool(file >> actual), "missing affine probe row");
        check::near(actual, 0, 0, "probe step");
        for (int d = 0; d < 3; ++d) {
            require(bool(file >> actual), "missing probe coordinate");
            check::near(actual, point[d], 1e-12, "probe position");
        }
        // Column groups: total E/B, self E/B, prescribed E/B. Linear Yee
        // gather must reproduce each independently defined affine field.
        for (int group = 0; group < 6; ++group) {
            for (int d = 0; d < 3; ++d) {
                const int source = group < 2 ? group : group - 2;
                const double expected = value(point, d, source) + (group < 2 ? value(point, d, source + 2) : 0);
                require(bool(file >> actual), "missing affine field component");
                check::near(actual, expected, 5e-6, "affine probe value at an interior point or physical wall");
            }
        }
    }
    file >> std::ws;
    require(file.peek() == std::char_traits<char>::eof(), "unexpected affine probe data");
}

void velocity_distribution_normalization() {
    Domain domain;
    domain.init(Vector3I(4, 4, 4), Vector3R(1, 1, 1));
    BoundaryConditionHandler boundaries;
    Species species;
    const nlohmann::json config = nlohmann::json::parse(
        R"({"Name":"Beam","Charge":-1,"Mass":2,"Density":1,"NumPartPerCell":3,"distribution":[]})");
    species.emplace("Beam", std::make_unique<ParticlesArray>(config, domain));
    ParticlesArray& beam = *species.at("Beam");
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            beam.add_particle(Particle({i + 0.5, j + 0.5, 1}, {0.3, 0.4, 0.25}));
        }
    }
    beam.add_particle(Particle({1, 1, 1}, {0, 0, 1}));   // upper velocity limit is excluded
    Field3d field(domain.size(), 3);
    DiagnosticMeasurements measured({domain, species, field, field, field, field, boundaries});
    const DistributionRequest request{"vz_vxy", {{{0, 1, 2}, {0, 1, 2}}}, {0, 0, 0}, {3, 4, 4}};
    measured.request_distribution("Beam", "test", request);
    measured.calculate();
    const Distribution& histogram = measured.distribution("Beam", "test");
    // Twelve markers in the spatial box, all in the same bin of area 1/4.
    check::near(histogram.values(0, 1) * 0.25, 12 * beam.mpw(), 1e-14, "integrated velocity distribution");
    check::near(histogram.values(0, 0) + histogram.values(1, 0) + histogram.values(1, 1), 0, 0, "empty bins");
}

void measurements_share_planes_and_observe_the_current_state() {
    Domain domain;
    BoundaryConditionHandler boundaries;
    domain.init(Vector3I(4, 4, 4), Vector3R(1, 1, 1));
    Species species;
    const auto config = nlohmann::json::parse(
        R"({"Name":"Beam","Charge":-1,"Mass":2,"Density":1,"NumPartPerCell":1,"distribution":[]})");
    species.emplace("Beam", std::make_unique<ParticlesArray>(config, domain));
    auto& beam = *species.at("Beam");
    beam.add_particle(Particle(Vector3R(2.3, 2.4, 2), Vector3R(0, 0, 1)));
    beam.currentOnGrid.data().setConstant(0.75);
    Field3d field(domain.size(), 3);
    field.data().setConstant(2);
    const DiagnosticSources sources{domain, species, field, field, field, field, boundaries};
    DiagnosticMeasurements measured(sources);
    SliceIndices first, second;
    const int z = GHOST_CELLS + 2;
    require(slice_indices({}, {}, {2.0}, domain)[2] == std::vector<int>{z},
            "a plane coordinate must select its physical node, not the storage index");
    first[2] = {z};
    second[2] = {z, z + 1};
    // Overlapping consumers must retain a union of planes, not duplicate grids.
    measured.request_second_moment("Beam", first);
    measured.request_second_moment("Beam", second);
    measured.request_spectrum("Beam");
    measured.request_spectrum("Beam");
    measured.request_total(TotalGridQuantity::Current, first);
    measured.request_total(TotalGridQuantity::Current, second);
    const Vector3R point(2, 2, 2);
    measured.request_probe(point, {});
    measured.request_probe(point, {"Beam"});
    bool premature_read = false;
    try {
        measured.spectrum("Beam");
    } catch (const std::logic_error&) {
        premature_read = true;
    }
    require(premature_read, "writers must not trigger a hidden measurement");
    // Stand in for a collision between requesting and sampling: v_z doubles.
    for (int cell = 0; cell < beam.size(); ++cell) {
        for (Particle& particle : beam(cell)) {
            particle.velocity.z() = 2;
        }
    }
    measured.calculate();
    const auto& moments = measured.second_moment("Beam");
    size_t stored = 0;
    for (const auto& component : moments) {
        require(component.size() == 2, "overlapping pressure requests duplicated a plane");
        for (const auto& plane : component) {
            stored += plane.values.capacity();
        }
    }
    check::near(stored, 6 * 2 * domain.size().x() * domain.size().y(), 0, "pressure cache must store planes only");
    // At integer z the entire linear shape lies in this plane: sum Pzz=m*w*vz^2.
    const double expected_moment = beam.mass() * beam.mpw() * 4;
    check::near(moments[2][0].values.data().sum(), expected_moment, 1e-13,
                "second moment must sample the velocity at measurement time");
    check::near(moments[2][1].values.norm(), 0, 0, "adjacent plane should have zero shape weight");
    check::near(0.5 * (measured.spectrum("Beam").minEnergy + measured.spectrum("Beam").maxEnergy),
                2 * beam.mass() * beam.mpw(), 1e-13, "spectrum uses current kinetic energy");
    int count = 0;
    for (int n : measured.spectrum("Beam").spectrum) {
        count += n;
    }
    check::near(count, 1, 0, "duplicate requests must not duplicate spectrum counts");
    require(measured.total(TotalGridQuantity::Current).size() == 2, "total requests must share planes");
    check::near(measured.total(TotalGridQuantity::Current)[0].values[0], 0.75, 0,
                "measurement must preserve the deposited current");
    check::near(measured.probe(point).densities.at("Beam"), -0.42, 1e-14, "probe requests must merge species");
    // A completed frame is stable; a fresh frame must observe the next state.
    for (int cell = 0; cell < beam.size(); ++cell) {
        for (Particle& particle : beam(cell)) {
            particle.velocity.z() = 3;
        }
    }
    field.data().setConstant(5);
    measured.calculate();
    check::near(moments[2][0].values.data().sum(), expected_moment, 1e-13, "completed frame was recomputed");
    check::near(measured.probe(point).fields[0].x(), 4, 0, "prepared probe changed with its source");
    DiagnosticMeasurements next(sources);
    next.request_second_moment("Beam", first);
    next.request_probe(point, {"Beam"});
    next.calculate();
    check::near(next.second_moment("Beam")[2][0].values.data().sum(), beam.mass() * beam.mpw() * 9, 1e-13,
                "new frame reused a stale pressure sample");
    check::near(next.probe(point).fields[0].x(), 10, 0, "new frame reused a stale probe");
    check::near(beam.currentOnGrid[0], 0.75, 0, "measuring redeposited the scheme current");
}

// Reference: each component deposited on the whole grid, then sliced.
std::array<FieldSlices, 6> sliced_full_second_moments(const ParticlesArray& species, const SliceIndices& planes,
                                                      const BoundaryConditionHandler& boundaries) {
    std::array<FieldSlices, 6> result;
    Field3d moment(species.get_domain().size(), 1);
    const std::array<std::array<double (*)(const Vector3R&, const Vector3R&, const Vector3R&), 2>, 6> components{
        {{coupling::radial_velocity, coupling::radial_velocity},
         {coupling::phi_velocity, coupling::phi_velocity},
         {coupling::z_velocity, coupling::z_velocity},
         {coupling::radial_velocity, coupling::phi_velocity},
         {coupling::radial_velocity, coupling::z_velocity},
         {coupling::z_velocity, coupling::phi_velocity}}};
    for (int c = 0; c < 6; ++c) {
        coupling::deposit_second_moment(species, moment, components[c][0], components[c][1]);
        boundaries.apply_to_fields(moment, FieldType::DENSITY, species.get_domain());
        result[c] = make_field_slices(moment.sizes(), 1, planes);
        add_field_to_slices(result[c], moment);
    }
    return result;
}

// Plane-only moments equal slices of the full-grid deposit: particles on, next
// to and between planes, planes on the ghost layers, with and without a cylinder.
void plane_second_moments_match_sliced_full_deposit(bool cylinder, bool periodic = false) {
    Domain domain;
    domain.init(Vector3I(7, 6, periodic ? 1 : 9), Vector3R(0.5, 0.7, 0.4));
    BoundaryConditionHandler boundaries;
    if (periodic) {
        boundaries = boundary_conditions_from_config(
            nlohmann::json::parse(
                R"({"Boundary_conditions":[{"periodic":[{"face":"XMIN"},{"face":"YMIN"},{"face":"ZMIN"}]}]})"),
            domain);
    }
    if (cylinder) {
        domain.set_cylinder(Vector3R(1.6, 2.2, 0), 1.5);
    }
    Species species;
    const nlohmann::json config = nlohmann::json::parse(
        R"({"Name":"Beam","Charge":-1,"Mass":3,"Density":1,"NumPartPerCell":2,"distribution":[]})");
    species.emplace("Beam", std::make_unique<ParticlesArray>(config, domain));
    ParticlesArray& beam = *species.at("Beam");
    std::mt19937 random(7);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const Vector3R box = domain.geom.box_max;
    for (int n = 0; n < 4000; ++n) {
        Vector3R coord(box.x() * unit(random), box.y() * unit(random), box.z() * unit(random));
        if (n % 5 == 0) {   // on a node plane along x
            coord.x() = domain.cell_size().x() * std::floor(coord.x() / domain.cell_size().x());
        }
        const Vector3R velocity(unit(random) - 0.5, unit(random) - 0.5, unit(random) - 0.5);
        beam.add_particle(Particle(coord, velocity));
    }
    Field3d field(domain.size(), 3);
    field.setZero();
    const DiagnosticSources sources{domain, species, field, field, field, field, boundaries};
    SliceIndices planes;
    planes[0] = {0, GHOST_CELLS + 3, domain.size().x() - 1};
    planes[1] = {GHOST_CELLS, GHOST_CELLS + 4};
    planes[2] = periodic ? std::vector<int>{GHOST_CELLS, GHOST_CELLS + 1}
                         : std::vector<int>{GHOST_CELLS + 5, domain.size().z() - 2};
    DiagnosticMeasurements measured(sources);
    measured.request_second_moment("Beam", planes);
    measured.calculate();
    const std::array<FieldSlices, 6>& fast = measured.second_moment("Beam");
    const std::array<FieldSlices, 6> reference = sliced_full_second_moments(beam, planes, boundaries);
    double scale = 0;
    double error = 0;
    for (int c = 0; c < 6; ++c) {
        require(fast[c].size() == reference[c].size(), "plane-only moments changed the plane list");
        for (size_t p = 0; p < fast[c].size(); ++p) {
            require(fast[c][p].axis == reference[c][p].axis && fast[c][p].position == reference[c][p].position,
                    "plane-only moments reordered planes");
            scale = std::max(scale, reference[c][p].values.data().cwiseAbs().maxCoeff());
            error = std::max(error, (fast[c][p].values.data() - reference[c][p].values.data()).cwiseAbs().maxCoeff());
        }
    }
    require(scale > 0, "the planes hold particles");
    check::near(error, 0, 1e-13 * scale, "plane-only second moments differ from sliced full deposit");
}

// Plane-only density equals slices of the whole-grid measurement, including the
// open-wall mask and periodic folding of aliases (also on a short periodic axis).
void plane_density_matches_sliced_full_measurement(bool periodic, ShapeType shape) {
    Domain domain;
    domain.init(Vector3I(7, 6, periodic ? 2 : 9), Vector3R(0.5, 0.7, 0.4));
    if (!periodic) {
        domain.set_cylinder(Vector3R(1.6, 2.2, 0), 1.5);
    }
    const BoundaryConditionHandler boundaries = boundary_conditions_from_config(
        nlohmann::json::parse(periodic ? R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}},)"
                                         R"({"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}]})"
                                       : R"({"Boundary_conditions":[{"open":[{"face":"CYLINDER"},)"
                                         R"({"face":"ZMIN"},{"face":"ZMAX"}]}]})"),
        domain);
    Species species;
    const nlohmann::json config = nlohmann::json::parse(
        R"({"Name":"Beam","Charge":-1,"Mass":3,"Density":1,"NumPartPerCell":2,"distribution":[]})");
    species.emplace("Beam", std::make_unique<ParticlesArray>(config, domain));
    ParticlesArray& beam = *species.at("Beam");
    std::mt19937 random(11);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const Vector3R box = domain.geom.box_max;
    for (int n = 0; n < 4000; ++n) {
        Vector3R coord(box.x() * unit(random), box.y() * unit(random), box.z() * unit(random));
        if (n % 5 == 0) {
            coord.x() = domain.cell_size().x() * std::floor(coord.x() / domain.cell_size().x());
        }
        beam.add_particle(Particle(coord, Vector3R(0, 0, 0)));
    }
    Field3d field(domain.size(), 3);
    field.setZero();
    DiagnosticSources sources{domain, species, field, field, field, field, boundaries};
    sources.density_shape = shape;
    SliceIndices planes;
    if (periodic) {
        // Lone planes in the lower alias bands: their aliases at +N lie in cells no
        // other plane selects. z (two cells) folds across every selected plane.
        planes[0] = {0};
        planes[1] = {GHOST_CELLS};
    } else {
        planes[0] = {0, GHOST_CELLS + 3, domain.size().x() - 1};
        planes[1] = {GHOST_CELLS, GHOST_CELLS + 4};
        planes[2] = {GHOST_CELLS, domain.size().z() - 2};
    }
    DiagnosticMeasurements measured(sources);
    measured.request_density("Beam", planes);
    measured.calculate();
    const FieldSlices& fast = measured.density_slices("Beam");
    FieldSlices reference = make_field_slices(domain.size(), 1, planes);
    add_field_to_slices(reference, measure_density(beam, domain, boundaries, shape));
    require(fast.size() == reference.size(), "plane-only density changed the plane list");
    double scale = 0;
    double error = 0;
    for (size_t p = 0; p < fast.size(); ++p) {
        scale = std::max(scale, reference[p].values.data().cwiseAbs().maxCoeff());
        error = std::max(error, (fast[p].values.data() - reference[p].values.data()).cwiseAbs().maxCoeff());
    }
    require(scale > 0, "the planes hold particles");
    check::near(error, 0, 1e-13 * scale, "plane-only density differs from sliced full measurement");
}
}   // namespace

int main() {
    const auto original = fs::current_path();
    const auto root =
        fs::temp_directory_path() /
        ("beren-output-test-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directory(root);
    const int result = check::run([&] {
        for (const std::string type : {"fields_2d", "density_2d", "current_2d", "pressure_2d"}) {
            // Instantaneous reference files must exist before averaged checks.
            for (auto mode : {OutputMode::Snapshots, OutputMode::Disabled, OutputMode::Averages, OutputMode::Both,
                              OutputMode::ZeroAverageWindow}) {
                check::scenario(type + ": " + mode_name(mode) + ", step 0 and full/residual windows",
                                [&] { verify_output_files_and_window_means(type, mode, root); });
            }
        }
        check::scenario("Plane-only second moments match the sliced full deposit, box",
                        [] { plane_second_moments_match_sliced_full_deposit(false); });
        check::scenario("Plane-only second moments match the sliced full deposit, cylinder",
                        [] { plane_second_moments_match_sliced_full_deposit(true); });
        check::scenario("plane-only pressure folds both normal and transverse periodic aliases",
                        [] { plane_second_moments_match_sliced_full_deposit(false, true); });
        for (bool periodic : {false, true}) {
            for (ShapeType shape : {ShapeType::Linear, ShapeType::Quadratic}) {
                check::scenario(std::string("Plane-only density matches the sliced full measurement, ") +
                                    (periodic ? "periodic" : "open cylinder") +
                                    (shape == ShapeType::Linear ? ", linear" : ", quadratic"),
                                [&] { plane_density_matches_sliced_full_measurement(periodic, shape); });
            }
        }
        check::scenario("Velocity distribution normalization", velocity_distribution_normalization);
        check::scenario("Shared measurement planes, current velocities and per-step lifetime",
                        measurements_share_planes_and_observe_the_current_state);
        verify_diagnostic_output_failures(root);
        check::scenario("Absent/empty outputs and diagnostic values create no files or directories",
                        [&] { absent_output_list_disables_outputs(root); });
        check::scenario("Tables and console read prepared values without inserting missing entries",
                        [&] { tables_and_console_preserve_prepared_values(root); });
        check::scenario("Probes reproduce independent affine Yee fields at multiple points and physical walls",
                        [&] { probes_reproduce_affine_yee_fields(root); });
        check::scenario("Scheduled fields, charge/current, recovery, probes and spectrum preserve values and cadence",
                        [&] { configured_dumps_preserve_values_and_cadence(root); });
    });
    fs::current_path(original);
    fs::remove_all(root);
    return result;
}
