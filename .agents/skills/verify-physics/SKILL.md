---
name: verify-physics
description: Compare a numerical change with its publication and independent physical checks.
---
1. Find the method in docs/physics/README.md. Open the cited edition and verify the equation number.
2. Trace the implementation with `git grep -n make_step -- srcBeren/simulation`.
   Map each term to its sign, normalization, time level, Yee location and boundary contribution.
3. Compare a limiting case with an analytic solution or independent scalar implementation in tests.
   State the tolerance and its source before measuring. Include a seam or wall if affected.
4. Run `(cd _build_cpu && ctest -L invariant --output-on-failure)` and the physical case
   from docs/testing.md. Report maximum error and limits of the comparison.
5. Record the equation, function, assumptions and intentional deviations in docs/physics.
   Mark missing evidence explicitly. Never infer an equation number from a different edition.
