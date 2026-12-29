# Absorbing Z electrodes with image charge in ECSIM-Corr

Use the following entries in the system configuration for variant C.

```json
{
  "Scheme": "ecsim_corr",
  "ImageZ": true,
  "ImageZZeroGather": true,
  "Boundary_conditions": [
    {"open": [{"face":"XMIN"},{"face":"XMAX"},{"face":"YMIN"},{"face":"YMAX"},
              {"face":"ZMIN"},{"face":"ZMAX"}]}
  ]
}
```

Both switches default to false. Enable them together. An earlier experimental
configuration with only ImageZ selected mirrored field interpolation (B).
This implementation rejects mismatched flags. Supply at least three Z cells
and exactly one absorbing condition per Z end. An individual `er0` object
with `mode` set to `solv` can replace the corresponding open face.
Use zero gaps. Other boundary types, including secondary emission and periodic
faces, are outside this mode. Lateral open boundaries keep the existing policy.
This change covers planar end faces only.

## Numerical convention

Stop an absorbed trajectory at impact. A virtual charge of opposite sign
then coincides with the particle. Its endpoint shape cancels the real shape.
Before applying the open mask, subtract exterior nodal charge and tangential
current from the first interior layer and add exterior normal current to the
adjacent interior half-edge. The same rule applies to trial currents.
Charged-species density output includes this signed image correction.

The particle gathers the usual masked fields. Prescribed tangential fields
on the electrode remain in place. In the linear response the full normal
current weight moves to the interior edge, while the electric-field column
keeps the original interior fraction. At 0.2 cells from the wall the two
weights are 1 and 0.7. This asymmetric coupling means that charge continuity
alone cannot verify the energy budget. Account separately for the boundary
work, including the normal current folded onto the interior edge. There is
no independent evolution equation for conductor surface charge.

## Verification

Run the CPU unit suite with BUILD_TESTS enabled. In particular,
`reflected_current` compares free edges with an explicit opposite-charge
trajectory in a padded box and checks the scalar and batched response at
both ends. `corrector_passes` tests continuity and prescribed field values
through the quadratic predictor and a trial pass, and rejects invalid inputs.
