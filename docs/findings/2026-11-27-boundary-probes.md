# Boundary and recovery probes at c646a2ce

**Symptom.** Historical small cases exposed failures outside the usual periodic
interior tests. These observations refer to that revision. They do not establish
whether each problem persists in later revisions.

**Cause and evidence.** Each row pairs the probe with the affected assumption.

| Probe | Historical result and mechanism |
| --- | --- |
| Symplectic offset nextafter(2, 0) | Adding one rounded to three, selecting step 2 outside the local buffer range −1…1. |
| Restart with two declared particles and one record | A partial population survived loading. Counts were not enforced. |
| Periodic initial cosine with mode (0.5, 0, 0) | Physical coordinates at periodic images gave inconsistent field copies. |
| x = 0.3, h = 0.1, zero x velocity | Division and multiplication by the reciprocal rounded to opposite sides of a cell face. |
| pressure_2d near a periodic seam | Equivalent planes at x = 0 and L gave Pzz of 0 and 0.75. Density agreed. |
| Long Corr half-path | Neighboring bins alone did not guarantee both quadratic shapes fit one four-node support. Continuity failed. |
| Reflection plus periodic crossing | Applying one boundary operation discarded the other coordinate correction. |
| First-half absorption of the last charged particle | Deposited work remained while the predicted kinetic energy available for scaling vanished. |
| Vacuum er0, 4³, h = 1, Δt = 0.4, ZMIN ring, 10 keV difference | First-step energyConserve was 1.81e-4 with zero energyRemovedJWork. Prescribed-field boundary work needs separate accounting. |

**Fix or prevention.** Reproduce the relevant probe before changing a kernel.
Check bounds after rounding, verify restart counts, compare periodic images and
test mixed crossings. Measure local continuity and separate external work from
closed-system error. No general fix is claimed here. The compatible-force change
in [PR 71](https://github.com/eaberendeev/ecsimcorr/pull/71) addresses a distinct
short-path mismatch between the electric gather and the path-current stencil.
