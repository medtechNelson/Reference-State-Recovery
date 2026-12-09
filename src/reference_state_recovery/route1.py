"""Toy Route 1 simulation: recover a healthy system from repeated visits.

The simulation uses a known polynomial time basis for low-rank-in-time drift
and noisy measurements of the dynamics matrix and forcing at post-onset visits.
It demonstrates identifiability under that model; it is not clinical validation.
"""
import argparse
import json
import os

import numpy as np


P = 3
VISIT_COUNTS = (3, 4, 6)
REPLICATES = 200
NOISE = 0.01
SEED = 15001


def _stable_matrix(rng):
    matrix = -(1.5 * np.eye(P) + 0.12 * rng.standard_normal((P, P)))
    while np.max(np.linalg.eigvals(matrix).real) >= -0.3:
        matrix = -(1.5 * np.eye(P) + 0.12 * rng.standard_normal((P, P)))
    return matrix


def _one_run(rng, n_visits):
    A0 = _stable_matrix(rng)
    g0 = rng.normal(size=P)
    # Two drift directions, with known basis functions that vanish at onset.
    G = rng.normal(scale=0.07, size=(2, P, P))
    h = rng.normal(scale=0.07, size=(2, P))
    times = np.linspace(0.2, 1.0, n_visits)
    design = np.column_stack((np.ones(n_visits), times, times**2))
    measured_A, measured_g = [], []
    for t in times:
        phi = np.array((t, t**2))
        measured_A.append(A0 + np.einsum("i,ijk->jk", phi, G)
                          + rng.normal(scale=NOISE, size=(P, P)))
        measured_g.append(g0 + phi @ h
                          + rng.normal(scale=NOISE, size=P))
    # OLS intercepts extrapolate A'(s) and g~(s) to onset, s=0.
    beta_A = np.linalg.lstsq(design, np.asarray(measured_A).reshape(n_visits, -1), rcond=None)[0]
    beta_g = np.linalg.lstsq(design, np.asarray(measured_g), rcond=None)[0]
    A_hat = beta_A[0].reshape(P, P)
    g_hat = beta_g[0]
    m0 = -np.linalg.solve(A0, g0)
    m_hat = -np.linalg.solve(A_hat, g_hat)
    return float(np.linalg.norm(m_hat - m0) / max(np.linalg.norm(m0), 1e-12))


def simulate(seed=SEED, replicates=REPLICATES):
    if replicates <= 0:
        raise ValueError("replicates must be a positive integer")
    rng = np.random.default_rng(seed)
    results = {}
    for n_visits in VISIT_COUNTS:
        errors = [_one_run(rng, n_visits) for _ in range(replicates)]
        results[str(n_visits)] = {
            "visits": n_visits,
            "replicates": replicates,
            "median_relative_reference_error": float(np.median(errors)),
            "p90_relative_reference_error": float(np.quantile(errors, 0.9)),
        }
    return {
        "route": 1,
        "seed": seed,
        "measurement_noise_sd": NOISE,
        "drift_basis": ["s", "s^2"],
        "results_by_visit_count": results,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="results/route1_simulation_results.json")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument(
        "--replicates",
        type=int,
        default=REPLICATES,
        help="number of independent runs per visit count (must be positive)",
    )
    args = parser.parse_args(argv)
    if args.replicates <= 0:
        parser.error("--replicates must be a positive integer")
    result = simulate(args.seed, args.replicates)
    output = os.path.abspath(args.output)
    os.makedirs(os.path.dirname(output), exist_ok=True)
    with open(output, "w", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
