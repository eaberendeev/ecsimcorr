#include "DiagnosticMeasurements.h"

#include <array>
#include <cassert>
#include <stdexcept>

#include "DensityMeasurements.h"
#include "IDiagnosticOutput.h"
#include "coupling/gather.h"
#include "coupling/moments.h"
#include "runtime/profiler.h"

namespace {
bool has_planes(const SliceIndices& planes) {
    return !planes[0].empty() || !planes[1].empty() || !planes[2].empty();
}

double sample_density(const Field3d& field, const Vector3R& point, const Domain& domain) {
    const Stencil3D<2> stencil = make_point_stencil<ShapeType::Linear>(domain.to_cell_coordinates(point));
    const Vector3I origin = to_storage_index(stencil.origin);
    const int i = origin.x();
    const int j = origin.y();
    const int k = origin.z();
    const double x0 = stencil(0, Axis::X);
    const double x1 = stencil(1, Axis::X);
    const double y0 = stencil(0, Axis::Y);
    const double y1 = stencil(1, Axis::Y);
    const double z0 = stencil(0, Axis::Z);
    const double z1 = stencil(1, Axis::Z);
    const double w000 = x0 * y0 * z0;
    const double w001 = x0 * y0 * z1;
    const double w010 = x0 * y1 * z0;
    const double w011 = x0 * y1 * z1;
    const double w100 = x1 * y0 * z0;
    const double w101 = x1 * y0 * z1;
    const double w110 = x1 * y1 * z0;
    const double w111 = x1 * y1 * z1;
    return w000 * field(i, j, k, 0) + w001 * field(i, j, k + 1, 0) + w010 * field(i, j + 1, k, 0) +
           w011 * field(i, j + 1, k + 1, 0) + w100 * field(i + 1, j, k, 0) + w101 * field(i + 1, j, k + 1, 0) +
           w110 * field(i + 1, j + 1, k, 0) + w111 * field(i + 1, j + 1, k + 1, 0);
}

// Raw second moments m*mpw*v_a*v_b (rr, pp, zz, rp, rz, zp) on the planes of
// `result`, all six in one pass: the planes of deposit_second_moment, from the
// two cell layers whose linear shape reaches each plane instead of every cell.
void deposit_second_moments_on_planes(const ParticlesArray& species, const FieldBoundaryConditions& boundaries,
                                      std::array<FieldSlices, 6>& result) {
    RECORD_TIMER;
    const Domain& domain = species.get_domain();
    const Array3D<std::vector<Particle>>& cells = species.cells();
    const Vector3I layers = cells.size();
    const double weight = species.mass() * species.mpw();
    const Vector3R center = domain.cylindrical_axis();
    for (size_t plane = 0; plane < result[0].size(); ++plane) {
        const int axis = result[0][plane].axis;
        const int position = result[0][plane].position;
        const int across1 = (axis + 1) % 3;
        const int across2 = (axis + 2) % 3;
        const bool normal_periodic = boundaries.is_periodic(axis);
        const bool periodic1 = boundaries.is_periodic(across1);
        const bool periodic2 = boundaries.is_periodic(across2);
        const int owner = domain.node_owner(position, axis, normal_periodic);
        const int period = normal_periodic ? domain.num_cells(axis) : layers[axis];
        for (int raw_node = owner % period; raw_node < layers[axis]; raw_node += period) {
            for (int layer = std::max(0, raw_node - 1); layer <= raw_node; ++layer) {
#pragma omp parallel for collapse(2) schedule(dynamic, 64)
                for (int a = 0; a < layers[across1]; ++a) {
                    for (int b = 0; b < layers[across2]; ++b) {
                        Vector3I cell;
                        cell[axis] = layer;
                        cell[across1] = a;
                        cell[across2] = b;
                        for (const Particle& particle : cells(cell.x(), cell.y(), cell.z())) {
                            const Stencil3D<2> stencil =
                                make_point_stencil<ShapeType::Linear>(domain.to_cell_coordinates(particle.coord));
                            const Vector3I start = to_storage_index(stencil.origin);
                            assert(start[axis] == layer);
                            const double normal = stencil(raw_node - start[axis], static_cast<Axis>(axis));
                            if (normal == 0) {
                                continue;
                            }
                            const Vector3R v =
                                coupling::cylindrical_velocity(particle.coord, particle.velocity, center);
                            const std::array<double, 6> moment{v.x() * v.x(), v.y() * v.y(), v.z() * v.z(),
                                                               v.x() * v.y(), v.x() * v.z(), v.z() * v.y()};
                            for (int n1 = 0; n1 < 2; ++n1) {
                                for (int n2 = 0; n2 < 2; ++n2) {
                                    const double w = weight * normal * stencil(n1, static_cast<Axis>(across1)) *
                                                     stencil(n2, static_cast<Axis>(across2));
                                    if (w == 0) {
                                        continue;
                                    }
                                    Vector3I node;
                                    node[axis] = 0;
                                    node[across1] = domain.node_owner(start[across1] + n1, across1, periodic1);
                                    node[across2] = domain.node_owner(start[across2] + n2, across2, periodic2);
                                    for (int c = 0; c < 6; ++c) {
#pragma omp atomic update
                                        result[c][plane].values(node.x(), node.y(), node.z(), 0) += w * moment[c];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // Copy folded transverse owners to their stored images within the slice.
        for (int a = 0; a < layers[across1]; ++a) {
            for (int b = 0; b < layers[across2]; ++b) {
                const int x = domain.node_owner(a, across1, periodic1);
                const int y = domain.node_owner(b, across2, periodic2);
                if (a == x && b == y) {
                    continue;
                }
                Vector3I node(0, 0, 0);
                Vector3I source(0, 0, 0);
                node[across1] = a;
                node[across2] = b;
                source[across1] = x;
                source[across2] = y;
                for (FieldSlices& component : result) {
                    component[plane].values(node.x(), node.y(), node.z(), 0) =
                        component[plane].values(source.x(), source.y(), source.z(), 0);
                }
            }
        }
    }
}
}   // namespace

void DiagnosticMeasurements::require_requests_open() const {
    if (ready_) {
        throw std::logic_error("Diagnostic measurement requests must precede calculate()");
    }
}

void DiagnosticMeasurements::require_ready() const {
    if (!ready_) {
        throw std::logic_error("Diagnostic measurements must be calculated before writing");
    }
}

void DiagnosticMeasurements::request_second_moment(const std::string& name, const SliceIndices& planes) {
    require_requests_open();
    include_slice_indices(moment_requests_[name], planes);
}

void DiagnosticMeasurements::request_spectrum(const std::string& name) {
    require_requests_open();
    spectrum_requests_.insert(name);
}

void DiagnosticMeasurements::request_density(const std::string& name) {
    require_requests_open();
    density_requests_.insert(name);
}

void DiagnosticMeasurements::request_density(const std::string& name, const SliceIndices& planes) {
    require_requests_open();
    include_slice_indices(density_plane_requests_[name], planes);
}

void DiagnosticMeasurements::request_total(TotalGridQuantity quantity, const SliceIndices& planes) {
    require_requests_open();
    include_slice_indices(total_requests_[static_cast<size_t>(quantity)], planes);
    if (quantity == TotalGridQuantity::ChargeDensity && has_planes(planes)) {
        for (const auto& [name, species] : sources_.species) {
            if (!species->is_neutral()) {
                request_density(name);
            }
        }
    }
}

void DiagnosticMeasurements::request_probe(const Vector3R& point, const std::vector<std::string>& names) {
    require_requests_open();
    auto& requested = probe_requests_[{point.x(), point.y(), point.z()}];
    requested.insert(names.begin(), names.end());
    for (const auto& name : names) {
        request_density(name);
    }
}

void DiagnosticMeasurements::request_particle_snapshot() {
    require_requests_open();
    snapshot_requested_ = true;
}

bool DiagnosticMeasurements::requires_particle_snapshot() const {
    if (sources_.device_moments != nullptr) {
        return snapshot_requested_;
    }
    return snapshot_requested_ || !density_requests_.empty() || !density_plane_requests_.empty() ||
           !spectrum_requests_.empty() || !moment_requests_.empty();
}

const Field3d& DiagnosticMeasurements::device_density(const std::string& name) {
    const std::map<std::string, Field3d>::const_iterator found = densities_.find(name);
    if (found != densities_.end()) {
        return found->second;
    }
    Field3d density(sources_.domain.size(), 1);
    sources_.device_moments->density(name, density);
    sources_.boundaries.apply_to_fields(density, FieldType::DENSITY, sources_.domain);
    return densities_.emplace(name, std::move(density)).first->second;
}

void DiagnosticMeasurements::calculate() {
    RECORD_TIMER;
    if (ready_) {
        return;
    }
    const bool device = sources_.device_moments != nullptr;
    for (const auto& name : density_requests_) {
        if (device) {
            device_density(name);
        } else {
            densities_.emplace(name, measure_density(*sources_.species.at(name), sources_.domain, sources_.boundaries,
                                                     sources_.density_shape));
        }
    }
    for (const std::pair<const std::string, SliceIndices>& request : density_plane_requests_) {
        const std::string& name = request.first;
        FieldSlices& slices = density_slices_[name];
        slices = make_field_slices(sources_.domain.size(), 1, request.second);
        if (densities_.contains(name) || device) {
            add_field_to_slices(slices, device ? device_density(name) : densities_.at(name));
        } else {
            add_field_to_slices(
                slices, measure_density_on_planes(*sources_.species.at(name), sources_.domain, sources_.boundaries,
                                                  sources_.density_shape, request.second));
        }
    }
    for (const auto& [name, planes] : moment_requests_) {
        const ParticlesArray& species = *sources_.species.at(name);
        std::array<FieldSlices, 6>& result = moments_[name];
        if (species.is_neutral() || !has_planes(planes)) {
            continue;
        }
        for (FieldSlices& component : result) {
            component = make_field_slices(sources_.domain.size(), 1, planes);
        }
        if (!device) {
            deposit_second_moments_on_planes(species, sources_.boundaries, result);
            continue;
        }
        Field3d moments(sources_.domain.size(), 6), component(sources_.domain.size(), 1);
        sources_.device_moments->second_moments(name, planes, moments);
        for (int c = 0; c < 6; ++c) {
            for (int i = 0; i < component.capacity(); ++i) {
                component[i] = moments[6 * i + c];
            }
            add_field_to_slices(result[c], component);
        }
    }
    for (const auto& name : spectrum_requests_) {
        spectra_.emplace(name, device ? sources_.device_moments->spectrum(name)
                                      : sources_.species.at(name)->calculate_energy_spectrum());
    }
    for (size_t index = 0; index < total_requests_.size(); ++index) {
        if (!has_planes(total_requests_[index])) {
            continue;
        }
        const bool charge = index == static_cast<size_t>(TotalGridQuantity::ChargeDensity);
        FieldSlices& result = totals_[index];
        result = make_field_slices(sources_.domain.size(), charge ? 1 : 3, total_requests_[index]);
        for (const auto& kv : sources_.species) {
            const ParticlesArray& species = *kv.second;
            if (!species.is_neutral()) {
                add_field_to_slices(result, charge ? densities_.at(kv.first) : species.currentOnGrid);
            }
        }
    }
    if (!probe_requests_.empty()) {
        require_gather_grid(sources_.electric, sources_.domain.grid);
        require_gather_grid(sources_.magnetic, sources_.domain.grid);
        require_gather_grid(sources_.external_electric, sources_.domain.grid);
        require_gather_grid(sources_.external_magnetic, sources_.domain.grid);
    }
    for (const auto& [position, names] : probe_requests_) {
        const Vector3R point(position[0], position[1], position[2]);
        const Vector3R normalized = sources_.domain.to_cell_coordinates(point);
        const Stencil3D<2> no = make_point_stencil<ShapeType::Linear>(normalized);
        const Stencil3D<2> sh = make_point_stencil<ShapeType::Linear>(normalized, Vector3R::Constant(0.5));
        const Vector3R en = interpolateE(sources_.electric, no, sh);
        const Vector3R bn = interpolateB(sources_.magnetic, no, sh);
        const Vector3R external_e = interpolateE(sources_.external_electric, no, sh);
        const Vector3R external_b = interpolateB(sources_.external_magnetic, no, sh);
        ProbeSample& result = probes_[position];
        result.fields = {en + external_e, bn + external_b, en, bn, external_e, external_b};
        for (const auto& name : names) {
            result.densities.emplace(name, sample_density(densities_.at(name), point, sources_.domain));
        }
    }
    ready_ = true;
}

const std::array<FieldSlices, 6>& DiagnosticMeasurements::second_moment(const std::string& name) const {
    require_ready();
    return moments_.at(name);
}

const EnergySpectrum& DiagnosticMeasurements::spectrum(const std::string& name) const {
    require_ready();
    return spectra_.at(name);
}

const Field3d& DiagnosticMeasurements::density(const std::string& name) const {
    require_ready();
    return densities_.at(name);
}

const FieldSlices& DiagnosticMeasurements::density_slices(const std::string& name) const {
    require_ready();
    return density_slices_.at(name);
}

const FieldSlices& DiagnosticMeasurements::total(TotalGridQuantity quantity) const {
    require_ready();
    return totals_[static_cast<size_t>(quantity)];
}

const ProbeSample& DiagnosticMeasurements::probe(const Vector3R& point) const {
    require_ready();
    return probes_.at({point.x(), point.y(), point.z()});
}

void write_diagnostics(int timestep, const Diagnostics& values, DiagnosticSources sources,
                       const std::vector<std::unique_ptr<IDiagnosticOutput>>& outputs,
                       const std::function<void()>& synchronize_particles) {
    RECORD_TIMER;
    DiagnosticMeasurements measured(sources);
    for (const auto& output : outputs) {
        output->request_measurements(timestep, measured);
    }
    if (synchronize_particles && measured.requires_particle_snapshot()) {
        synchronize_particles();
    }
    measured.calculate();
    for (const auto& output : outputs) {
        output->output(timestep, values, measured);
    }
}
