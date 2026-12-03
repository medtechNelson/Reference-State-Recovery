"""Worked example: one cohort, one new patient, estimate and recover the reference state.
Uses the exp16 generator (p = 4, 75% of the alteration common by squared size). Run: python3 example.py"""
import importlib.util, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sp = importlib.util.spec_from_file_location("exp16", os.path.join(HERE, "exp16.py")); E = importlib.util.module_from_spec(sp); sp.loader.exec_module(E)
np.set_printoptions(precision=3, suppress=True)
th = np.deg2rad(30.0); cs, hs = E.KAPPA*np.cos(th), E.KAPPA*np.sin(th)
rng = np.random.default_rng(2024)
est = [E.draw(rng, cs, hs) for _ in range(200)]; cal = [E.draw(rng, cs, hs) for _ in range(200)]
for q in est+cal: q["Dh"] = q["D"] + E.SE*rng.standard_normal((E.P, E.P))
Dbar = np.mean([q["Dh"] for q in est], axis=0)
rho = E.oq(np.array([E.spec(q["Dh"]) for q in cal]), 0.1)
eps = E.oq(np.array([E.spec(q["Dh"]-Dbar) for q in cal]), 0.1)
print("cohort: 200 estimation + 200 calibration people; rho_hat = %.3f, eps_hat = %.3f (centred spread is %.0f%% of rho)" % (rho, eps, 100*eps/rho))
rows = []; first = None
for i in range(10):
    q = E.draw(rng, cs, hs); Ap, g, m0 = q["Ap"], q["g"], q["m0"]
    mp = -np.linalg.solve(Ap, g); Ac = Ap - Dbar; mc = -np.linalg.solve(Ac, g)
    ec, ep = E.ell(Ac, g, eps), E.ell(Ap, g, rho)
    rows.append((np.linalg.norm(mp-m0)/np.linalg.norm(m0), np.linalg.norm(mc-m0)/np.linalg.norm(m0), E.inside(m0, ec), E.inside(m0, ep)))
    if i == 0: first = (q, mp, mc, ec, ep)
q, mp, mc, ec, ep = first; m0 = q["m0"]
print("\nPerson 1 (reference state, one value per regulated variable)")
print("  true reference m0        ", m0)
print("  adapted state (plug-in)  ", mp, "  relative error %.1f%%" % (100*np.linalg.norm(mp-m0)/np.linalg.norm(m0)))
print("  RSR estimate (centred)   ", mc, "  relative error %.1f%%" % (100*np.linalg.norm(mc-m0)/np.linalg.norm(m0)))
print("  per-variable range in the centred set (Prop 3 i):")
c, R2, L, Li = ec
for j in range(E.P):
    w = np.zeros(E.P); w[j] = 1; half = np.sqrt(R2*(w@Li@w)); print("    variable %d: %.3f to %.3f   (true %.3f)" % (j+1, c[j]-half, c[j]+half, m0[j]))
print("\n10 new people: plug-in error, RSR error, reference inside centred set, inside plug-in set")
for r in rows: print("  %5.1f%%  %5.1f%%   %s   %s" % (100*r[0], 100*r[1], r[2], r[3]))
print("  median error  plug-in %.1f%%  RSR %.1f%%" % (100*np.median([r[0] for r in rows]), 100*np.median([r[1] for r in rows])))
import json as _j
_c, _R2, _L, _Li = ec
_rng = []
for j in range(E.P):
    w = np.zeros(E.P); w[j] = 1; half = float(np.sqrt(_R2*(w@_Li@w))); _rng.append([float(_c[j]-half), float(_c[j]+half)])
_j.dump(dict(rho_hat=float(rho), eps_hat=float(eps), m0=m0.tolist(), plug_in=mp.tolist(), rsr=mc.tolist(),
    err_plug=float(np.linalg.norm(mp-m0)/np.linalg.norm(m0)), err_rsr=float(np.linalg.norm(mc-m0)/np.linalg.norm(m0)), ranges=_rng,
    ten=[dict(err_plug=float(r[0]), err_rsr=float(r[1]), in_centred=bool(r[2]), in_plugin_set=bool(r[3])) for r in rows],
    median_plug=float(np.median([r[0] for r in rows])), median_rsr=float(np.median([r[1] for r in rows]))),
    open(os.path.join(HERE, "example_results.json"), "w"), indent=1)
# figure: coordinates 1 and 2
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def ellipse(e, idx):
    c, R2, L, Li = e; S = np.ix_(idx, idx); C = np.linalg.inv(Li[S]); w, V = np.linalg.eigh(C)
    t = np.linspace(0, 2*np.pi, 200); circ = np.c_[np.cos(t), np.sin(t)]*np.sqrt(R2)
    return c[idx] + circ@(V@np.diag(1/np.sqrt(w))).T
idx = [0, 1]
fig, ax = plt.subplots(figsize=(6.2, 5.0), dpi=200)
a = ellipse(ep, idx); b = ellipse(ec, idx)
ax.fill(a[:, 0], a[:, 1], color="#cfd8e3", label="Norm-class set (spread about zero)")
ax.fill(b[:, 0], b[:, 1], color="#7fa6cf", alpha=0.8, label="Centred set (spread about the cohort's typical alteration)")
ax.plot(*mp[idx], "s", color="#8a8a8a", ms=8, label="Adapted state (plug-in)")
ax.plot(*mc[idx], "o", color="#1f5fa8", ms=8, label="RSR estimate")
ax.plot(*m0[idx], "*", color="#c0392b", ms=15, label="True reference")
ax.set_xlabel("Regulated variable 1"); ax.set_ylabel("Regulated variable 2"); ax.set_aspect("equal", adjustable="datalim")
ax.legend(frameon=False, fontsize=7.5, loc="best"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "worked_example.png"))
