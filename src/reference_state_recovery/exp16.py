"""Reproduce the paper's linear, alteration-centred Route 2 experiment.

The experiment checks the exact error identity, projection inequality, and how
estimation error and set coverage vary with the shared alteration fraction.
Run ``python -m reference_state_recovery.exp16`` from an installed checkout,
or execute this file directly from the repository root.
"""
import argparse
import json
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.abspath(os.path.join(HERE, "..", "..", "results"))
P, K, NC, SA, SG, ALPHA = 4, 2, 3, 0.15, 0.3, 0.1
R_COH, N_TEST, N_EST, N_CAL, SE, KAPPA = 40, 75, 200, 200, 0.01, 0.30
sig = lambda M: np.linalg.svd(M, compute_uv=False)
spec = lambda M: np.linalg.norm(M, 2)
g0 = np.random.default_rng(15000)
while True:
    Apop = -(1.2*np.eye(P) + 0.25*g0.standard_normal((P, P)))
    if np.all(np.linalg.eigvals(Apop).real < -0.4): break
Bmat = g0.standard_normal((P, NC))*0.5
Lq, _ = np.linalg.qr(g0.standard_normal((P, K))); Pperp = np.eye(P) - Lq@Lq.T
sigma0 = sig(Apop)[-1]
def punit(rng):
    Z = Pperp@rng.standard_normal((P, P)); return Z/spec(Z)
S = punit(g0)

def draw(rng, c_str, h_str):
    cov = rng.standard_normal(NC)
    while True:
        A = Apop + SA*rng.standard_normal((P, P))
        if np.all(np.linalg.eigvals(A).real < -0.3):
            D = sigma0*(c_str*S + h_str*punit(rng)*rng.uniform(0.5, 1.5))
            Ap = A + D
            if sig(Ap)[-1] > 1e-3 and np.linalg.eigvals(Ap).real.max() < -0.05: break
    g = 1.6 + Bmat@cov + SG*rng.standard_normal(P)
    return dict(c=cov, A=A, g=g, D=D, Ap=Ap, m0=-np.linalg.solve(A, g))

def oq(v, a):
    n = len(v); k = int(np.ceil((1-a)*(n+1)))
    return np.sort(v)[min(k, n)-1] if k <= n else np.inf

def ell(Ap, g, rho):
    if rho >= sig(Ap)[-1]*(1-1e-9): return None
    L = Ap.T@Ap - rho**2*np.eye(P); Li = np.linalg.inv(L)
    c = -Li@Ap.T@g; R2 = c@L@c - g@g
    return c, R2, L, Li

def inside(m, e):
    if e is None: return True
    c, R2, L, _ = e
    return R2 >= 0 and (m-c)@L@(m-c) <= R2 + 1e-12

def project(x, e):
    """Euclidean projection of x onto the ellipsoid {(m-c)'L(m-c) <= R2}."""
    c, R2, L, _ = e
    if R2 < 0: return c
    if (x-c)@L@(x-c) <= R2: return x
    w, V = np.linalg.eigh(L); z = V.T@(x-c)
    f = lambda mu: np.sum(w*z**2/(1+mu*w)**2) - R2
    lo, hi = 0.0, 1.0
    while f(hi) > 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    mu = (lo+hi)/2
    return c + V@(z/(1+mu*w))

def run(theta_deg, seed):
    rng = np.random.default_rng(seed); th = np.deg2rad(theta_deg)
    cs, hs = KAPPA*np.cos(th), KAPPA*np.sin(th)
    out = dict(err_plug=[], err_cent=[], err_cov=[], err_cov_proj=[], xi_plug=[], xi_cent=[], xi_ratio=[], bnd_plug=[], bnd_cent=[], cov_cent=[], cov_plug=[],
               ident=[], proj_viol=0, proj_pyth_viol=0, proj_n=0, eps_over_rho=[])
    for r in range(R_COH):
        est = [draw(rng, cs, hs) for _ in range(N_EST)]; cal = [draw(rng, cs, hs) for _ in range(N_CAL)]
        for q in est+cal: q["Dh"] = q["D"] + SE*rng.standard_normal((P, P))
        Dbar = np.mean([q["Dh"] for q in est], axis=0)
        rho = oq(np.array([spec(q["Dh"]) for q in cal]), ALPHA)
        eps = oq(np.array([spec(q["Dh"]-Dbar) for q in cal]), ALPHA)
        X = np.c_[np.ones(N_EST), np.array([q["c"] for q in est])]
        beta = np.linalg.lstsq(X, np.array([q["m0"] for q in est]), rcond=None)[0]
        for _ in range(N_TEST):
            q = draw(rng, cs, hs); Ap, g, m0 = q["Ap"], q["g"], q["m0"]; n0 = np.linalg.norm(m0)
            mp = -np.linalg.solve(Ap, g); At = Ap - Dbar
            if sig(At)[-1] < 1e-6: continue
            mt = -np.linalg.solve(At, g)
            # exact identity with the true Delta and the cohort D (no noise on the patient)
            lhs = m0 - mt; rhs = np.linalg.solve(q["A"], (q["D"]-Dbar)@mt)
            out["ident"].append(float(np.max(np.abs(lhs-rhs))))
            out["err_plug"].append(np.linalg.norm(mp-m0)/n0); out["err_cent"].append(np.linalg.norm(mt-m0)/n0)
            xc = np.r_[1, q["c"]]@beta; out["err_cov"].append(np.linalg.norm(xc-m0)/n0)
            e_c = ell(At, g, eps); e_p = ell(Ap, g, rho)
            out["cov_cent"].append(inside(m0, e_c)); out["cov_plug"].append(inside(m0, e_p))
            xi = rho/sig(Ap)[-1]; xt = eps/sig(At)[-1]
            out["xi_plug"].append(xi); out["xi_cent"].append(xt)
            out["xi_ratio"].append(xt/xi); out["eps_over_rho"].append(eps/rho)
            out["bnd_plug"].append(xi/(1-xi) if xi < 1 else np.inf); out["bnd_cent"].append(xt/(1-xt) if xt < 1 else np.inf)
            if e_c is not None and inside(m0, e_c):
                px = project(xc, e_c); out["proj_n"] += 1
                d0 = np.linalg.norm(xc-m0); d1 = np.linalg.norm(px-m0)
                if d1 > d0 + 1e-9: out["proj_viol"] += 1
                if d1**2 > d0**2 - np.linalg.norm(xc-px)**2 + 1e-9: out["proj_pyth_viol"] += 1
                out["err_cov_proj"].append(d1/n0)
    med = lambda k: float(np.median(out[k]))
    fin = lambda k: float(np.median([x for x in out[k] if np.isfinite(x)])) if any(np.isfinite(x) for x in out[k]) else None
    return dict(theta_deg=theta_deg, common_share=float(np.cos(th)**2), n=len(out["err_plug"]),
        med_err_plug=med("err_plug"), med_err_cent=med("err_cent"), err_ratio=med("err_cent")/med("err_plug"),
        frac_cent_beats_plug=float(np.mean(np.array(out["err_cent"]) < np.array(out["err_plug"]))),
        med_err_cov=med("err_cov"), med_err_cov_proj=med("err_cov_proj"),
        med_xi_plug=med("xi_plug"), med_xi_cent=med("xi_cent"),
        med_xi_ratio=med("xi_ratio"), med_eps_over_rho=med("eps_over_rho"),
        unbounded_plug=float(np.mean(~np.isfinite(out["bnd_plug"]))), unbounded_cent=float(np.mean(~np.isfinite(out["bnd_cent"]))),
        med_bound_plug=fin("bnd_plug"), med_bound_cent=fin("bnd_cent"),
        coverage_cent=float(np.mean(out["cov_cent"])), coverage_plug=float(np.mean(out["cov_plug"])),
        max_identity_err=float(np.max(out["ident"])), proj_n=out["proj_n"], proj_violations=out["proj_viol"], proj_pyth_violations=out["proj_pyth_viol"])

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        default=os.path.join(RESULTS_DIR, "simulation_results.json"),
        help="JSON output path (default: %(default)s)",
    )
    args = parser.parse_args(argv)
    res = {}
    for i, th in enumerate([0, 15, 30, 45, 60, 75, 90]):
        res[str(th)] = run(th, 16000+i); r = res[str(th)]
        print(th, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k in
              ("med_err_plug", "med_err_cent", "err_ratio", "med_xi_plug", "med_xi_cent", "med_xi_ratio", "med_eps_over_rho", "coverage_cent", "max_identity_err", "proj_violations", "proj_n", "unbounded_plug", "unbounded_cent")}, flush=True)
    output_path = os.path.abspath(args.output)
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w") as f:
        json.dump(res, f, indent=1)
    print(f"Wrote {output_path}", flush=True)


if __name__ == "__main__":
    main()
