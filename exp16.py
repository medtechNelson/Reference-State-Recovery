"""exp16: accuracy of the cohort-centred RSR estimate.

Checks, for each angle theta (share of the alteration people have in common):
  1. the exact identity  m0 - mt = A^-1 (D - Dbar) mt;
  2. the projection inequality (Prop 6 f): projecting the covariate-only
     estimate onto the centred set never moves it away from m0, and the
     Pythagorean form of that inequality holds;
  3. how the gain of the centred estimate over the plug-in depends on theta;
  4. how often the error stays within xi * ||m0||, where xi = radius / sigma_min.

Run:  python3 exp16.py            (about 25 s; writes results/results16.json)
      python3 exp16.py --out PATH
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so `import rsr` works from any directory, also under python -I

from rsr.linalg import relative_error, smallest_singular_value
from rsr.sets import contains, ellipsoid, project
from rsr.simulation import alteration_strengths, calibrate_cohort, draw_person

DEFAULT_OUT = os.path.join(HERE, "results", "results16.json")

ALPHA = 0.1      # conformal miscoverage level
R_COH = 40       # cohorts per angle
N_TEST = 75      # new people per cohort
N_EST = 200      # estimation sample per cohort (gives Dbar)
N_CAL = 200      # calibration sample per cohort (gives rho, eps)

THETAS = [0, 15, 30, 45, 60, 75, 90]
BASE_SEED = 16000   # angle i uses seed BASE_SEED + i

# Fields echoed to the console while running
SHOWN = ("med_err_plug", "med_err_cent", "err_ratio", "med_xi_ratio", "med_eps_over_rho",
         "coverage_cent", "max_identity_err", "proj_violations", "proj_n",
         "unbounded_plug", "unbounded_cent")


def error_bound(xi):
    """Relative error bound xi / (1 - xi); infinite when xi >= 1."""
    return xi / (1 - xi) if xi < 1 else np.inf


def run(theta_deg, seed):
    rng = np.random.default_rng(seed)
    common, specific = alteration_strengths(theta_deg)

    keys = ("err_plug", "err_cent", "err_cov", "err_cov_proj", "xi_ratio", "eps_over_rho",
            "xi", "xic", "held_plug", "held_cent",
            "bnd_plug", "bnd_cent", "cov_cent", "cov_plug", "ident")
    out = {k: [] for k in keys}
    proj_n = proj_viol = proj_pyth_viol = 0

    for _ in range(R_COH):
        cohort = calibrate_cohort(rng, common, specific, N_EST, N_CAL, ALPHA)
        Dbar, rho, eps = cohort.Dbar, cohort.rho, cohort.eps

        # Covariate-only predictor of m0: linear regression on the estimation half
        X = np.c_[np.ones(N_EST), np.array([q["c"] for q in cohort.estimation])]
        Y = np.array([q["m0"] for q in cohort.estimation])
        beta = np.linalg.lstsq(X, Y, rcond=None)[0]

        for _ in range(N_TEST):
            q = draw_person(rng, common, specific)
            Ap, g, m0 = q["Ap"], q["g"], q["m0"]

            m_plug = -np.linalg.solve(Ap, g)     # adapted state, ignores the alteration
            At = Ap - Dbar                       # centred Jacobian
            if smallest_singular_value(At) < 1e-6:
                continue
            m_cent = -np.linalg.solve(At, g)     # cohort-centred RSR estimate

            # 1. exact identity, with the true D (no measurement noise on the patient)
            lhs = m0 - m_cent
            rhs = np.linalg.solve(q["A"], (q["D"] - Dbar) @ m_cent)
            out["ident"].append(float(np.max(np.abs(lhs - rhs))))

            m_cov = np.r_[1, q["c"]] @ beta
            out["err_plug"].append(relative_error(m_plug, m0))
            out["err_cent"].append(relative_error(m_cent, m0))
            out["err_cov"].append(relative_error(m_cov, m0))

            e_cent = ellipsoid(At, g, eps)
            e_plug = ellipsoid(Ap, g, rho)
            out["cov_cent"].append(contains(e_cent, m0))
            out["cov_plug"].append(contains(e_plug, m0))

            xi_plug = rho / smallest_singular_value(Ap)
            xi_cent = eps / smallest_singular_value(At)
            out["xi_ratio"].append(xi_cent / xi_plug)
            out["eps_over_rho"].append(eps / rho)
            out["xi"].append(xi_plug)
            out["xic"].append(xi_cent)
            # does the error stay within xi * ||m0||? (held_plug, held_cent)
            n0 = np.linalg.norm(m0)
            out["held_plug"].append(np.linalg.norm(m_plug - m0) <= xi_plug * n0)
            out["held_cent"].append(np.linalg.norm(m_cent - m0) <= xi_cent * n0)
            out["bnd_plug"].append(error_bound(xi_plug))
            out["bnd_cent"].append(error_bound(xi_cent))

            # 2. projection inequality, only meaningful when m0 is in the set
            if e_cent is not None and contains(e_cent, m0):
                m_proj = project(m_cov, e_cent)
                proj_n += 1
                d_before = np.linalg.norm(m_cov - m0)
                d_after = np.linalg.norm(m_proj - m0)
                if d_after > d_before + 1e-9:
                    proj_viol += 1
                if d_after**2 > d_before**2 - np.linalg.norm(m_cov - m_proj)**2 + 1e-9:
                    proj_pyth_viol += 1
                out["err_cov_proj"].append(relative_error(m_proj, m0))

    return summarise(theta_deg, out, proj_n, proj_viol, proj_pyth_viol)


def summarise(theta_deg, out, proj_n, proj_viol, proj_pyth_viol):
    def med(k):
        return float(np.median(out[k])) if out[k] else None

    def finite_med(k):
        vals = [x for x in out[k] if np.isfinite(x)]
        return float(np.median(vals)) if vals else None

    def frac_unbounded(k):
        return float(np.mean(~np.isfinite(out[k])))

    err_plug, err_cent = np.array(out["err_plug"]), np.array(out["err_cent"])
    if len(err_plug) == 0:
        raise RuntimeError("theta=%s: every test person was skipped; nothing to summarise" % theta_deg)
    return dict(
        theta_deg=theta_deg,
        common_share=float(np.cos(np.deg2rad(theta_deg)) ** 2),
        n=len(err_plug),
        med_err_plug=med("err_plug"),
        med_err_cent=med("err_cent"),
        err_ratio=med("err_cent") / med("err_plug"),
        frac_cent_beats_plug=float(np.mean(err_cent < err_plug)),
        med_err_cov=med("err_cov"),
        med_err_cov_proj=med("err_cov_proj"),
        med_xi_ratio=med("xi_ratio"),
        med_xi=med("xi"),
        med_xic=med("xic"),
        held_plug=float(np.mean(out["held_plug"])),
        held_cent=float(np.mean(out["held_cent"])),
        med_eps_over_rho=med("eps_over_rho"),
        unbounded_plug=frac_unbounded("bnd_plug"),
        unbounded_cent=frac_unbounded("bnd_cent"),
        med_bound_plug=finite_med("bnd_plug"),
        med_bound_cent=finite_med("bnd_cent"),
        coverage_cent=float(np.mean(out["cov_cent"])),
        coverage_plug=float(np.mean(out["cov_plug"])),
        max_identity_err=float(np.max(out["ident"])),
        proj_n=proj_n,
        proj_violations=proj_viol,
        proj_pyth_violations=proj_pyth_viol,
    )


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=DEFAULT_OUT, help="where to write the JSON results")
    args = ap.parse_args(argv)

    res = {}
    for i, th in enumerate(THETAS):
        r = run(th, BASE_SEED + i)
        res[str(th)] = r
        shown = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k in SHOWN}
        print(th, shown, flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
