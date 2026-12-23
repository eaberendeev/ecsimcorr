// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2024, for licensing details see the LICENSE file

#pragma once

#include "simulation_ecsim_base.h"

// Ordinary ECSIM: x^{n-1/2} -> x^{n+1/2}, then v^n -> v^{n+1}.
// "Scheme": "ecsim_whitney" takes the lowest Whitney forms for the gather, the
// response and the current: piecewise constant along an E edge and across a B
// face, linear otherwise. The force of a gradient field is then the gradient of
// the CIC potential, and the point current is nearly continuity-consistent for
// short paths. Charge is still not conserved exactly.
class SimulationEcsim : public SimulationEcsimBase {
   public:
    using SimulationEcsimBase::SimulationEcsimBase;
    void make_step(int timestep) override;
    void diagnostic_values(Diagnostics& diagnostic) const override;
    void drift_particles_and_assemble_response();
    void advance_particle_velocities();

   protected:
    void prepare_diagnostic_currents() override;

   private:
    // Shape of the half-shifted gather factors: Linear (ECSIM) or NGP (Whitney).
    const ShapeType shifted_shape_ =
        system_config.value("Scheme", std::string("ecsim")) == "ecsim_whitney" ? ShapeType::NGP : ShapeType::Linear;
};
