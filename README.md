# Reference State Recovery

Nelson Igbiriki's paper, *Reference State Recovery: Set-Valued Estimation of an Unobserved Counterfactual Baseline*, proposes three ways to recover a person's unobserved disease-free reference state. This repository organizes the material into a shared model and one folder per route, with computational simulations for all three routes and a worked example for Route 2. These demonstrations do not validate RSR on patient data.

## The three routes

**Route 1 — the person's own visits.** Use repeated post-onset measurements of the person's dynamics and forcing. A stated low-rank drift model links those observations back to the healthy system. The onset date and drift law can identify the reference exactly under the model; one recorded pre-onset value can instead narrow it to a finite set of candidates. No cohort is required. See [route-1/](route-1/README.md) and paper §5.

**Route 2 — one visit and a qualifying cohort.** Combine the person's post-onset observation with a cohort whose members were observed before and after onset. The cohort estimates typical disease-related changes. The patient and cohort must be exchangeable under the stated selection criteria. The paper gives alteration-centred and residual-centred estimates, including a shrinkage choice that can use held-out cohort members. See [route-2/](route-2/README.md) and paper.

**Route 3 — records and laws about the person.** Intersect the reference set with constraints from person-specific evidence, such as a valid old measurement, an unchanged balance relation, a bounded set-point shift, or a measured row. Each evidence channel has its own premise, constraint, and miss probability. Enough independent exact constraints can identify the reference; weaker or uncertain channels leave a set. Many clinical channels in the paper are proposals to test, not established facts. See [route-3/](route-3/README.md) and paper §7.

## Supporting folders

- [main/](main/README.md) — shared reference-state model and how the three routes supply missing information.
- [src/](src/README.md) — installable Python package with simulations for all three routes.
- [lean/](lean/README.md) — Lean formalization of the shared equilibrium identity and structural route claims.
- [examples/](examples/README.md) — one-cohort worked example for Route 2.
- [results/](results/README.md) — saved simulation summaries and worked-example output.

## Install

Python 3.9 or newer is required.

```bash
python3 -m pip install -e .
```

## Run the Route 2 simulation

```bash
rsr-simulate
```

The simulation evaluates alteration angles of 0°, 15°, 30°, 45°, 60°, 75°, and 90°. It runs 40 cohorts per setting, with 200 estimation subjects, 200 calibration subjects, and 75 held-out subjects per cohort. Results are written to `results/simulation_results.json`. Use `--output PATH` to choose another destination.

To run it from the repository without installing the command:

```bash
python3 src/reference_state_recovery/exp16.py
```

## Run the Route 1 and Route 3 demonstrations

After installing the package, run `rsr-route1-simulate` for repeated-visit extrapolation and `rsr-route3-simulate` for personal evidence constraints. Each writes a JSON summary under `results/`; use `--output PATH` to choose another location. Route 1 assumes a known quadratic drift basis. Route 3 uses exact independent linear constraints. Both are toy demonstrations of their stated assumptions, not clinical validation. See [route-1/](route-1/README.md) and [route-3/](route-3/README.md) for details.

## Build the Lean formal model

The Lean project formalizes structural identities used by the route demonstrations; it does not reproduce their Monte Carlo simulations. After installing Lean, build it with:

```bash
cd lean
lake build
```

See [lean/](lean/README.md) for the formalization scope and pinned toolchain.

## Run Python checks

After installing the package, run the quick tests with:

```bash
python3 -m unittest discover -s tests -v
```

The simulation workflow also runs Route 1 and Route 3 smoke simulations alongside Route 2.

## Run the worked example

```bash
python3 examples/worked_example.py
```

This runs one estimation cohort and one calibration cohort of 200 people each, then evaluates ten new people. It writes `results/worked_example_results.json` and `results/worked_example.png`.

## Scope of the Route 2 simulation

The simulation uses the linear alteration-centred Route 2 case. Estimation, calibration, and held-out subjects share an alteration distribution, reflecting the exchangeability condition. The code also fixes the forcing across healthy and altered systems and generates stable systems with a preserved subspace. These are simulation assumptions. A shifted cohort can lose coverage, and the paper's benchmark includes settings where Route 2 does not outperform a healthy-population average.

The reported Route 2 uncertainty sets use a finite-sample calibration quantile with nominal miscoverage `alpha = 0.1`. Interpret their coverage under the stated exchangeability and model assumptions. Route 1 and Route 3 demonstrations have separate assumptions described above and in their route folders.

## Citation and license

Please cite Nelson Dorbo Igbiriki, *Reference State Recovery: Set-Valued Estimation of an Unobserved Counterfactual Baseline*. Citation metadata is in [CITATION.cff](CITATION.cff). The repository is distributed under the [MIT License](LICENSE).
