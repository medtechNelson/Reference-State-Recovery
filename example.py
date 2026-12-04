"""Worked example: one cohort, ten new patients, estimate and recover the reference state.

Uses the exp16 generator with p = 4 and theta = 30 degrees (75% of the
alteration, by squared size, is common to everyone).

Run:  python3 example.py
Writes results/example_results.json and results/worked_example.png.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so `import rsr` works from any directory, also under python -I

from rsr.linalg import relative_error
from rsr.sets import contains, ellipsoid
from rsr.simulation import P, alteration_strengths, calibrate_cohort, draw_person

OUT_DIR = os.path.join(HERE, "results")

THETA_DEG = 30.0
SEED = 2024
N_EST, N_CAL, ALPHA = 200, 200, 0.1
N_PEOPLE = 10


def estimate_one(q, cohort):
    """Plug-in and centred estimates plus both confidence sets for one person."""
    Ap, g = q["Ap"], q["g"]
    m_plug = -np.linalg.solve(Ap, g)
    Ac = Ap - cohort.Dbar
    m_rsr = -np.linalg.solve(Ac, g)
    return m_plug, m_rsr, ellipsoid(Ac, g, cohort.eps), ellipsoid(Ap, g, cohort.rho)


def plot(first, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    q, m_plug, m_rsr, e_cent, e_plug = first
    m0, idx = q["m0"], [0, 1]
    fig, ax = plt.subplots(figsize=(6.2, 5.0), dpi=200)
    if e_plug is not None and not e_plug.is_empty:
        a = e_plug.boundary_2d(idx)
        ax.fill(a[:, 0], a[:, 1], color="#cfd8e3", label="Norm-class set (spread about zero)")
    if e_cent is not None and not e_cent.is_empty:
        b = e_cent.boundary_2d(idx)
        ax.fill(b[:, 0], b[:, 1], color="#7fa6cf", alpha=0.8,
                label="Centred set (spread about the cohort's typical alteration)")
    ax.plot(*m_plug[idx], "s", color="#8a8a8a", ms=8, label="Adapted state (plug-in)")
    ax.plot(*m_rsr[idx], "o", color="#1f5fa8", ms=8, label="RSR estimate")
    ax.plot(*m0[idx], "*", color="#c0392b", ms=15, label="True reference")
    ax.set_xlabel("Regulated variable 1")
    ax.set_ylabel("Regulated variable 2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(frameon=False, fontsize=7.5, loc="best")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    np.set_printoptions(precision=3, suppress=True)
    rng = np.random.default_rng(SEED)
    common, specific = alteration_strengths(THETA_DEG)

    cohort = calibrate_cohort(rng, common, specific, N_EST, N_CAL, ALPHA)
    rho, eps = cohort.rho, cohort.eps
    print("cohort: %d estimation + %d calibration people; rho_hat = %.3f, eps_hat = %.3f "
          "(centred spread is %.0f%% of rho)" % (N_EST, N_CAL, rho, eps, 100 * eps / rho))

    rows, first = [], None
    for i in range(N_PEOPLE):
        q = draw_person(rng, common, specific)
        m_plug, m_rsr, e_cent, e_plug = estimate_one(q, cohort)
        m0 = q["m0"]
        rows.append(dict(err_plug=float(relative_error(m_plug, m0)),
                         err_rsr=float(relative_error(m_rsr, m0)),
                         in_centred=contains(e_cent, m0),
                         in_plugin_set=contains(e_plug, m0)))
        if i == 0:
            first = (q, m_plug, m_rsr, e_cent, e_plug)

    q, m_plug, m_rsr, e_cent, _ = first
    m0 = q["m0"]
    print("\nPerson 1 (reference state, one value per regulated variable)")
    print("  true reference m0        ", m0)
    print("  adapted state (plug-in)  ", m_plug, "  relative error %.1f%%" % (100 * rows[0]["err_plug"]))
    print("  RSR estimate (centred)   ", m_rsr, "  relative error %.1f%%" % (100 * rows[0]["err_rsr"]))
    if e_cent is None or e_cent.is_empty:
        ranges = None
        print("  centred set is %s for this person; no per-variable ranges"
              % ("unbounded" if e_cent is None else "empty"))
    else:
        ranges = e_cent.coordinate_ranges()
        print("  per-variable range in the centred set (Prop 3 i):")
        for j in range(P):
            print("    variable %d: %.3f to %.3f   (true %.3f)" % (j + 1, ranges[j, 0], ranges[j, 1], m0[j]))

    print("\n%d new people: plug-in error, RSR error, reference inside centred set, inside plug-in set" % N_PEOPLE)
    for r in rows:
        print("  %5.1f%%  %5.1f%%   %s   %s" % (100 * r["err_plug"], 100 * r["err_rsr"], r["in_centred"], r["in_plugin_set"]))
    med_plug = float(np.median([r["err_plug"] for r in rows]))
    med_rsr = float(np.median([r["err_rsr"] for r in rows]))
    print("  median error  plug-in %.1f%%  RSR %.1f%%" % (100 * med_plug, 100 * med_rsr))

    os.makedirs(OUT_DIR, exist_ok=True)
    result = dict(rho_hat=float(rho), eps_hat=float(eps), m0=m0.tolist(), plug_in=m_plug.tolist(),
                  rsr=m_rsr.tolist(), err_plug=rows[0]["err_plug"], err_rsr=rows[0]["err_rsr"],
                  ranges=None if ranges is None else ranges.tolist(), ten=rows,
                  median_plug=med_plug, median_rsr=med_rsr)
    with open(os.path.join(OUT_DIR, "example_results.json"), "w") as f:
        json.dump(result, f, indent=1)
    plot(first, os.path.join(OUT_DIR, "worked_example.png"))
    print("\nwrote results/example_results.json and results/worked_example.png")


if __name__ == "__main__":
    main()
