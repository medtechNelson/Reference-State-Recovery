"""Toy Route 3 simulation: intersect a reference set with personal records.

Independent exact linear evidence channels constrain the person's reference
state and reduce the affine candidate-set dimension.
"""
import argparse
import json
import os

import numpy as np


P = 4
CHANNEL_COUNTS = (0, 1, 2, 3, 4, 6)
REPLICATES = 500
SEED = 15003


def _one_run(rng, n_channels):
    A = -(1.4 * np.eye(P) + 0.1 * rng.standard_normal((P, P)))
    while np.max(np.linalg.eigvals(A).real) >= -0.2:
        A = -(1.4 * np.eye(P) + 0.1 * rng.standard_normal((P, P)))
    g = rng.normal(size=P)
    m0 = -np.linalg.solve(A, g)
    H = rng.normal(size=(n_channels, P))
    # Exact personal record/law constraints: H m0 = y.
    y = H @ m0
    estimate = np.linalg.lstsq(H, y, rcond=None)[0] if n_channels else np.zeros(P)
    rank = int(np.linalg.matrix_rank(H)) if n_channels else 0
    return {
        "rank": rank,
        "remaining_dimension": P - rank,
        "relative_least_squares_error": float(
            np.linalg.norm(estimate - m0) / max(np.linalg.norm(m0), 1e-12)
        ),
        "exact_constraints_satisfied": bool(
            not n_channels or np.allclose(H @ m0, y, atol=1e-12)
        ),
    }


def simulate(seed=SEED, replicates=REPLICATES):
    if replicates <= 0:
        raise ValueError("replicates must be a positive integer")
    rng = np.random.default_rng(seed)
    results = {}
    for count in CHANNEL_COUNTS:
        runs = [_one_run(rng, count) for _ in range(replicates)]
        dims = [run["remaining_dimension"] for run in runs]
        errors = [run["relative_least_squares_error"] for run in runs]
        results[str(count)] = {
            "channels": count,
            "replicates": replicates,
            "median_constraint_rank": float(np.median([run["rank"] for run in runs])),
            "median_remaining_dimension": float(np.median(dims)),
            "fraction_fully_identified": float(np.mean(np.asarray(dims) == 0)),
            "median_relative_least_squares_error": float(np.median(errors)),
        }
    return {
        "route": 3,
        "seed": seed,
        "state_dimension": P,
        "evidence_model": "independent exact linear constraints H m0 = y",
        "results_by_channel_count": results,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="results/route3_simulation_results.json")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument(
        "--replicates",
        type=int,
        default=REPLICATES,
        help="number of independent runs per channel count (must be positive)",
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
