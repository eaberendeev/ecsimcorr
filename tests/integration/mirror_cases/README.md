# Mirror tests of the kinetic schemes

| Case | Input | What is compared |
|---|---|---|
| `loss_cone.py` + `loss_cone_check.py` | two coils, mirror ratio 5.67, open walls, 16 x 16 x 64 cells, 5 keV test electrons (16k markers, density 1e-6) at the centre, `Omega_e dt` = 2 at the centre and 11 in the throats | escaped fraction against `1 - sqrt(1 - B0 / Bmax)` (10 %); at most 1 % may leave in the second half of the run |

Each scheme has a thin `tests/integration/loss_cone_<scheme>/` directory:

```
python3 tests/integration/run_integration.py --test loss_cone_ecsim_corr_quad
```

## Results

2026-12-02, Release build on master + the quadratic point predictor;
theory 0.0933 (averaged over the cloud), `dt = 2`.

| Scheme | escaped | error |
|---|---:|---:|
| `ecsim` | 0.0917 | 1.7 % |
| `ecsim_corr`, 1 pass | 0.0919 | 1.5 % |
| `ecsim_corr`, quadratic point predictor, 0 passes | 0.0919 | 1.5 % |

The step is limited by the one-cell move of the 5 keV tail electrons;
`dt = 2` keeps them within it.

The leak over the second half (0.35 % in earlier runs at dt 0.5 to 5) is not scattering:
these are slow electrons of the cone still on their way out.
All schemes push the same Boris orbits here, and at this field gradient
Boris keeps the magnetic moment well enough at `Omega_e dt` up to 11 (it gets
the gyrophase and the orbit radius wrong; in general it does not conserve the
moment at large `Omega_e dt` in a nonuniform field). The plasma is a test
population with no field of its own, so the predictor variants cannot differ:
the case checks the push, the mirror field and the open walls, not the
predictor, and it does not test the self-consistent magnetization.
