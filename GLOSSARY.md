# Beren3D glossary

Use the first column in new prose. Keep published symbols, existing APIs and input keys intact.
Avoid the last column when the distinction matters.

| Term | Meaning in this code | Avoid: |
| --- | --- | --- |
| Species | Particles sharing physical parameters. Legacy variables sometimes say sort. | sort, particle type |
| Macro-particle | One computational marker carrying a density weight | physical particle |
| mpw | Species density divided by markers per cell | cell-integrated particle count |
| Cell | Physical grid volume or its particle bin | node |
| Logical node | Integer grid index before the storage offset | array offset |
| Storage index | Index including ghost layers | physical coordinate |
| Ghost layer | Extra grid storage around the physical domain | extra physical cell |
| Gather | Interpolate grid quantities to a particle | deposit |
| Deposit | Accumulate particle contributions on the grid | gather |
| Point current | Current evaluated at one particle position | path current |
| Path current | Current integrated along a trajectory and normalized by the time step | predictor current |
| Response matrix L | Linear particle contribution to the field system | mass of a particle |
| Predictor field | Intermediate electric field driving the push | final electric field |
| Corrector pass | Extra trial push and field refinement in Corr | full time step |
| Energy balance | Energy change with the applicable work and flux terms | total energy |
| Continuity residual | Local charge change per time plus current divergence | net charge |
| Raw second moment | Mass-weighted velocity product including bulk motion | thermal pressure |
| Checkpoint | Saved state for continuation under supported conditions | diagnostic snapshot |
