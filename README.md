# Reference State Recovery

Nelson Igbiriki's paper, *Reference State Recovery: Set-Valued Estimation of an Unobserved Counterfactual Baseline*, proposes **three routes** for recovering an unobserved reference state. The repository documentation is organized into [`main/`](main/README.md), [`route-1/`](route-1/README.md), [`route-2/`](route-2/README.md), and [`route-3/`](route-3/README.md). This repository includes a linear simulation and worked example for **Route 2**; Routes 1 and 3 are proposed in the paper but have no implementations here. This is a methods demonstration with simulated data, not a clinical tool or validation on patient data.

## The three proposed routes

Each route has its own top-level folder and README with its description and repository status. The [`main/`](main/README.md) folder contains the project overview.

| Route | Documentation | Repository implementation |
| --- | --- | --- |
| Route 1 | [`route-1/README.md`](route-1/README.md) | No implementation in this repository |
| Route 2 | [`route-2/README.md`](route-2/README.md) | Linear simulation and worked example |
| Route 3 | [`route-3/README.md`](route-3/README.md) | No implementation in this repository |

The route folders contain route-specific documentation. The current scripts and outputs remain at the paths shown below and belong to Route 2.

## Repository contents

```text
.
├── main/
│   └── README.md                    # Project overview and folder map
├── route-1/
│   └── README.md                    # Route 1 description and status
├── route-2/
│   └── README.md                    # Route 2 description and implementation map
├── route-3/
│   └── README.md                    # Route 3 description and status
├── examples/
│   ├── README.md                    # Example usage and generated outputs
│   └── worked_example.py             # One cohort and ten new people
├── results/
│   ├── README.md                    # Result files and regeneration commands
│   ├── simulation_results.json       # Simulation summary across seven settings
│   ├── worked_example_results.json   # Numerical output from the example
│   └── worked_example.png            # Two-dimensional set visualization (generated)
├── src/
│   ├── README.md                    # Source package map
│   └── reference_state_recovery/
│       ├── __init__.py
│       └── exp16.py                  # Simulation model and experiment
├── LICENSE
├── README.md
├── requirements.txt
├── pyproject.toml
└── CITATION.cff
```

The JSON files are included as reference outputs. Running a script regenerates its corresponding JSON file; the worked example also generates the PNG. Generated files with the same names are overwritten.

## Requirements and installation

Python 3.9 or newer is required. From the repository root, install the package and its dependencies in editable mode:

```bash
python3 -m pip install -e .
```

The simulation uses NumPy for random draws and linear algebra. Matplotlib creates the worked-example figure. `requirements.txt` is also provided for installing the runtime dependencies without installing the package.

## Run the simulation

```bash
rsr-simulate
```

Or run directly from the repository without installing the package:

```bash
python3 src/reference_state_recovery/exp16.py
```

The simulation evaluates seven settings, with alteration angles of 0°, 15°, 30°, 45°, 60°, 75°, and 90°. At each setting it simulates 40 cohorts, each with 200 estimation subjects, 200 calibration subjects, and 75 held-out subjects (3,000 held-out subjects per setting). It prints selected summary statistics as it runs and writes the full summaries to `results/simulation_results.json`. Give `--output PATH` to write the JSON elsewhere.

The angle controls how much of the alteration is shared across people: the model's common share is `cos²(angle)`. Seeds are fixed in the script. Reproducibility is intended for the same code and numerical-library versions; NumPy does not promise bit-for-bit random-stream compatibility across all versions.

## Run the worked example

```bash
python3 examples/worked_example.py
```

This uses one estimation cohort and one calibration cohort of 200 people each, then evaluates ten new people at a 30° alteration angle (75% common share). It prints the estimated and true reference state for one person, per-variable ranges from the centred set, and error and coverage comparisons for the ten people. It writes:

- `results/worked_example_results.json` — estimates, errors, per-variable ranges, and per-person set membership.
- `results/worked_example.png` — a two-dimensional view of the plug-in and centred sets and the point estimates for the first two variables.

The example uses a fixed random seed (`2024`) and can be run independently of the full simulation.

## Assumptions and interpretation

The Route 2 simulation follows the paper's linear alteration-centred case. Its estimation cohort, calibration cohort, and held-out people are drawn from the same alteration distribution, representing the exchangeability requirement in the paper. A cohort with shifted severity, direction, or a missing subgroup can lose coverage. The simulation also fixes the forcing across healthy and altered systems (`b = 0`) and generates stable systems with a preserved subspace. These are simulation choices, not general properties of disease.

The sets use a finite-sample calibration quantile with nominal miscoverage `alpha = 0.1`. Coverage depends on exchangeability and the stated model. `med_xi_plug` and `med_xi_cent` report the median relative error guarantees for the plug-in and centred estimates. A smaller guarantee does not mean the centred estimate has smaller error for every person. The paper's broader benchmark also reports settings where Route 2 does not outperform a healthy-population average.

The set is bounded when its uncertainty radius is below the smallest singular value of the corresponding system matrix (`xi < 1`). The paper's stronger exact-identification claim additionally requires the uncertainty class to be compatible with stability. The simulation enforces stability for generated systems, but the centred matrix is an estimate and need not itself be stable. Interpret the set under the assumptions and limits stated in the paper, not as unconditional clinical evidence.

## Model and terminology

For each simulated person, the reference state is defined by the linear system

```text
m₀ = −A⁻¹g
```

The observed, altered system uses `Aₚ = A + D`, where `D` is the person's alteration matrix and `g` is the input vector. The **plug-in estimate** solves the observed system directly. RSR estimates the cohort's typical alteration from the estimation subjects and subtracts it from the observed system before solving. Calibration subjects provide empirical spectral-norm thresholds for the uncertainty sets: `rho` for the uncentred alteration and `eps` for the alteration after cohort centring.

In the simulation output, `med_err_plug` and `med_err_cent` are median relative errors for the plug-in and centred estimates; `coverage_plug` and `coverage_cent` are the fractions of reference states inside their corresponding sets. `common_share` records the simulated shared fraction. Other fields report bounds, covariance-based estimates, projection behavior, and the numerical error in the identity checked by the experiment.

## Citation and license

Please cite Nelson Dorbo Igbiriki, *Reference State Recovery: Set-Valued Estimation of an Unobserved Counterfactual Baseline*. Citation metadata is provided in [CITATION.cff](CITATION.cff). See [LICENSE](LICENSE) for the repository's license terms.
