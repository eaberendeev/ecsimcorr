# Reference work distorted step timings

**Symptom.** Profiling d6eb0858 showed periodic steps taking 11–12 s against 4–5 s
in the sparse ECSIM case (50 × 50 × 30, two markers per cell per species).

**Cause.** The default validation period of ten triggered extra matrix assembly
and solver work. Sampling fewer steps could miss that cost.

**Evidence.** The sparse profile attributed about 46% to the solve, 23% to periodic
operator folding and 16% to CSR assembly. Particle work accounted for about 10%.
These proportions predate the response changes and are workload-specific.

**Fix or prevention.** Commit 93bd598e removed runtime response and solver reference
checks. Retain independent comparisons in tests. Inspect individual steps before
excluding outliers. For parallel state comparison use the repeated reference runs
from [PR 40](https://github.com/eaberendeev/ecsimcorr/pull/40). On an 8 × 6 × 4
three-step, four-thread case the maximum position difference across repeats reached
1.11e-16, already larger than a blanket 1e-16 absolute threshold.
