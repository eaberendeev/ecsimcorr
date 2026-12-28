# Combining point-current flush paths cost time

**Symptom.** A simplification tested against fb85c94 during [PR 39](https://github.com/eaberendeev/ecsimcorr/pull/39)
slowed the single-thread linear point-current kernel.

**Cause.** Separating the origin calculation from the change to a common compile-time
flush specialization isolated the slowdown to the flush variant. No hardware-level
cause was established.

**Evidence.** At 128 particles per cell, five paired runs with 14 samples per variant
per pair gave medians of 12.344 ms (base), 13.101 (combined), 12.502 (origin alone)
and 13.493 (flush alone). These are historical kernel measurements.

**Fix or prevention.** Keep separate flush paths in that change. Measure the parts
of a proposed simplification independently before attributing a speedup.
