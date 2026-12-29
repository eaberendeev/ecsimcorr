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

// Sum the particle shape at one stored node. A quadratic shape can reach
// this node from four adjacent cell layers along each axis.
double density_at_image(const ParticlesArray& species, ShapeType shape, const Vector3I& node) {
    const CellArray<ParticleBin>& cells = species.cells();
    double (*const weight)(const double&) = shape == ShapeType::Linear ? Shape : Shape2;
    const Vector3I logical = to_node_index(node);
    double sum = 0;
    for (int i = node.x() - 2; i <= node.x() + 1; ++i) {
        for (int j = node.y() - 2; j <= node.y() + 1; ++j) {
            for (int k = node.z() - 2; k <= node.z() + 1; ++k) {
                if (!cells.contains(i, j, k)) {
                    continue;
                }
                for (const Particle& p : cells(i, j, k)) {
                    const Vector3R r = species.get_domain().to_cell_coordinates(p.coord);
                    sum += weight(logical.x() - r.x()) * weight(logical.y() - r.y()) * weight(logical.z() - r.z());
                }
            }
        }
    }
    return species.mpw() * (species.is_neutral() ? 1.0 : species.charge()) * sum;
}

// Fold periodic images before interpolating the probe.
double local_density_at_node(const ParticlesArray& species, const FieldBoundaryConditions& bc, ShapeType shape,
                             Vector3I node) {
    const Domain& domain = species.get_domain();
    Vector3I period;
    for (int d = 0; d < 3; ++d) {
        period[d] = bc.is_periodic(d) ? domain.num_cells(d) : domain.size()[d];
        node[d] %= period[d];
    }
    double sum = 0;
    for (int i = node.x(); i < domain.size().x(); i += period.x()) {
        for (int j = node.y(); j < domain.size().y(); j += period.y()) {
            for (int k = node.z(); k < domain.size().z(); k += period.z()) {
                sum += density_at_image(species, shape, {i, j, k});
            }
        }
    }
    return sum;
}

double probe_density(const DiagnosticSources& sources, const ParticlesArray& species, const Stencil3D<2>& stencil) {
    const Vector3I start = to_storage_index(stencil.origin);
    Field3d nodes;
    nodes.resize_local(sources.domain.size(), start, start + Vector3I::Constant(2), 1);
    for (int i = start.x(); i <= start.x() + 1; ++i) {
        for (int j = start.y(); j <= start.y() + 1; ++j) {
            for (int k = start.z(); k <= start.z() + 1; ++k) {
                nodes(i, j, k, 0) =
                    local_density_at_node(species, sources.boundaries, sources.density_shape, {i, j, k});
            }
        }
    }
    sources.boundaries.apply_nonperiodic_to_fields(nodes, FieldType::DENSITY, sources.domain);
    return gather_linear_component<0>(nodes, stencil, stencil, stencil);
}

// Raw second moments m*mpw*v_a*v_b (rr, pp, zz, rp, rz, zp) on the planes of
// `result`, all six in one pass: the planes of deposit_second_moment, from the
// two cell layers whose linear shape reaches each plane instead of every cell.
void deposit_second_moments_on_planes(const ParticlesArray& species, const FieldBoundaryConditions& boundaries,
                                      std::array<FieldSlices, 6>& result) {
    RECORD_TIMER;
    const Domain& domain = species.get_domain();
    const CellArray<ParticleBin>& cells = species.cells();
    const Vector3I layers = cells.sizes();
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
                        if (!cells.contains(cell.x(), cell.y(), cell.z())) {
                            continue;
                        }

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

    for (FieldSlices& component : result) {
        collect_slices(component);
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
        for (const Species::value_type& entry : sources_.species) {
            if (!entry.second->is_neutral()) {
                request_density(entry.first, planes);
            }
        }
    }
}

void DiagnosticMeasurements::request_probe(const Vector3R& point, const std::vector<std::string>& names) {
    require_requests_open();
    std::set<std::string>& requested = probe_requests_[{point.x(), point.y(), point.z()}];
    requested.insert(names.begin(), names.end());
}

void DiagnosticMeasurements::calculate() {
    RECORD_TIMER;
    if (ready_) {
        return;
    }
    for (const std::string& name : density_requests_) {
        densities_.emplace(name, measure_density(*sources_.species.at(name), sources_.domain, sources_.boundaries,
                                                 sources_.density_shape));
    }
    for (const std::pair<const std::string, SliceIndices>& entry : density_plane_requests_) {
        const std::string& name = entry.first;
        const SliceIndices& planes = entry.second;
        FieldSlices& slices = density_slices_[name];
        slices = make_field_slices(sources_.domain.size(), 1, planes);
        if (densities_.contains(name)) {
            add_field_to_slices(slices, densities_.at(name));
        } else {
            add_field_to_slices(slices, measure_density_on_planes(*sources_.species.at(name), sources_.domain,
                                                                  sources_.boundaries, sources_.density_shape, planes));
        }
        collect_slices(slices);
    }
    for (const std::pair<const std::string, SliceIndices>& entry : moment_requests_) {
        const std::string& name = entry.first;
        const SliceIndices& planes = entry.second;
        const ParticlesArray& species = *sources_.species.at(name);
        std::array<FieldSlices, 6>& result = moments_[name];
        if (species.is_neutral() || !has_planes(planes)) {
            continue;
        }
        for (FieldSlices& component : result) {
            component = make_field_slices(sources_.domain.size(), 1, planes);
        }
        deposit_second_moments_on_planes(species, sources_.boundaries, result);
    }
    for (const std::string& name : spectrum_requests_) {
        spectra_.emplace(name, sources_.species.at(name)->calculate_energy_spectrum());
    }
    for (size_t index = 0; index < total_requests_.size(); ++index) {
        if (!has_planes(total_requests_[index])) {
            continue;
        }
        const bool charge = index == static_cast<size_t>(TotalGridQuantity::ChargeDensity);
        FieldSlices& result = totals_[index];
        result = make_field_slices(sources_.domain.size(), charge ? 1 : 3, total_requests_[index]);
        for (const Species::value_type& entry : sources_.species) {
            const std::string& name = entry.first;
            const std::unique_ptr<ParticlesArray>& species = entry.second;
            if (species->is_neutral()) {
                continue;
            }
            if (charge) {
                // Density planes are already collected on the writer.
                for (FieldSlice& plane : result) {
                    for (const FieldSlice& source : density_slices_.at(name)) {
                        if (plane.axis == source.axis && plane.position == source.position) {
                            plane.values += source.values;
                            break;
                        }
                    }
                }
            } else {
                add_field_to_slices(result, species->currentOnGrid);
            }
        }
        if (charge) {
            continue;
        }
        collect_slices(result);
    }
    if (!probe_requests_.empty()) {
        require_gather_grid(sources_.electric, sources_.domain.grid);
        require_gather_grid(sources_.magnetic, sources_.domain.grid);
        require_gather_grid(sources_.external_electric, sources_.domain.grid);
        require_gather_grid(sources_.external_magnetic, sources_.domain.grid);
        calculate_probes();
    }
    ready_ = true;
}

void DiagnosticMeasurements::calculate_probes() {
    const Mpi::DomainDecomp partition(sources_.domain.size());
    std::vector<double> samples;
    for (const std::pair<const Point, std::set<std::string>>& entry : probe_requests_) {
        const Point& position = entry.first;
        const std::set<std::string>& names = entry.second;
        const Vector3R point(position[0], position[1], position[2]);
        const Vector3R r = sources_.domain.to_cell_coordinates(point);
        const Stencil3D<2> no = make_point_stencil<ShapeType::Linear>(r);
        const Stencil3D<2> sh = make_point_stencil<ShapeType::Linear>(r, Vector3R::Constant(0.5));
        const Vector3I cell = to_storage_index(no.origin);
        const bool owner = partition.contains(cell.x(), cell.y(), cell.z());
        std::array<Vector3R, 4> fields{};
        if (owner) {
            fields = {interpolateE(sources_.electric, no, sh), interpolateB(sources_.magnetic, no, sh),
                      interpolateE(sources_.external_electric, no, sh),
                      interpolateB(sources_.external_magnetic, no, sh)};
        }
        for (const Vector3R& field : fields) {
            samples.insert(samples.end(), field.data, field.data + 3);
        }
        for (const std::string& name : names) {
            if (densities_.contains(name)) {
                samples.push_back(owner ? gather_linear_component<0>(densities_.at(name), no, no, no) : 0.0);
            } else {
                samples.push_back(probe_density(sources_, *sources_.species.at(name), no));
            }
        }
    }
    Mpi::sum_to_root(samples.data(), static_cast<int>(samples.size()));
    if (!Mpi::is_root()) {
        return;
    }
    std::vector<double>::const_iterator it = samples.begin();
    for (const std::pair<const Point, std::set<std::string>>& entry : probe_requests_) {
        const Point& position = entry.first;
        const std::set<std::string>& names = entry.second;
        ProbeSample& sample = probes_[position];
        std::array<Vector3R, 6>& f = sample.fields;
        for (int d = 2; d < 6; ++d) {
            std::copy_n(it, 3, f[d].data);
            it += 3;
        }
        f[0] = f[2] + f[4];
        f[1] = f[3] + f[5];
        for (const std::string& name : names) {
            sample.densities[name] = *it++;
        }
    }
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
                       const std::vector<std::unique_ptr<IDiagnosticOutput>>& outputs) {
    RECORD_TIMER;
    DiagnosticMeasurements measured(sources);
    for (const std::unique_ptr<IDiagnosticOutput>& output : outputs) {
        output->request_measurements(timestep, measured);
    }
    measured.calculate();
    for (const std::unique_ptr<IDiagnosticOutput>& output : outputs) {
        output->output(timestep, values, measured);
    }
}
