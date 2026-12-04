# Reference-State-Recovery

Simulation code and results for "Reference State Recovery": set-valued estimation of a disease-free counterfactual baseline from altered data. Reproduces all tables and figures in the paper.

## Layout

```
rsr/                 the method and the simulated population
  linalg.py          singular values, spectral norm, relative error
  sets.py            conformal quantile, confidence ellipsoid, coordinate ranges, projection
  simulation.py      fixed population (seed 15000), person generator, cohort calibration
exp16.py             main experiment: accuracy of the cohort-centred estimate vs. the plug-in
example.py           worked example: one cohort, ten new patients, figure
results/             committed outputs (results16.json, example_results.json, worked_example.png)
tests/               pytest suite (also run by GitHub Actions on every push)
```

## Running

Python 3.9 or later.

```bash
pip install -r requirements.txt
```

```bash
python3 exp16.py
```

```bash
python3 example.py
```

```bash
python3 -m pytest -q
```

`exp16.py` takes about 25 seconds and writes `results/results16.json` (use `--out PATH` to write elsewhere). `example.py` takes about a second and writes `results/example_results.json` and `results/worked_example.png`.

## Reproducibility

All randomness comes from fixed seeds: 15000 for the population, 16000 + i for the i-th angle in `exp16.py`, and 2024 in `example.py`. Running either script regenerates the committed files byte for byte (checked with Python 3.13, NumPy 2.5.3, matplotlib 3.11.2). Another BLAS/LAPACK build can change the last digit of some floats, so the tests compare against the committed results with a relative tolerance of 1e-9 rather than byte for byte. The order of the random draws in `rsr/simulation.py` is part of that contract, so change it only if you intend to regenerate the results.

## What exp16 reports

For each angle theta in {0, 15, ..., 90} degrees, cos²(theta) is the share of the squared alteration that everyone has in common. Each angle runs 40 cohorts (200 estimation + 200 calibration people) and 75 new people per cohort. Key fields in `results16.json`:

| field | meaning |
| --- | --- |
| `med_err_plug`, `med_err_cent` | median relative error of the plug-in (adapted state) and the centred RSR estimate |
| `err_ratio` | `med_err_cent / med_err_plug` |
| `coverage_cent`, `coverage_plug` | share of people whose true reference lies inside the centred / norm-class set |
| `med_eps_over_rho` | centred conformal radius relative to the uncentred one |
| `med_xi`, `med_xic` | median xi = radius / σ_min for the plug-in (rho / σ_min(A′)) and the centred estimate (eps / σ_min(A′ − D̄)) |
| `held_plug`, `held_cent` | share of people whose error is within xi · ‖m0‖ |
| `unbounded_*` | share of people for whom the set is unbounded (radius ≥ σ_min) |
| `max_identity_err` | largest violation of m0 − m̃ = A⁻¹(D − D̄)m̃; should be at machine precision |
| `proj_violations`, `proj_pyth_violations` | failures of the projection inequality (Prop 6 f); should be 0 |
