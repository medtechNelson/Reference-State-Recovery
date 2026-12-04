"""Simulated population used in exp16 and the worked example.

Each person has a stable Jacobian A (all eigenvalues with real part < -0.3),
an input g driven by NC observed covariates, and a reference state
m0 = -A^-1 g. Disease alters the Jacobian to A' = A + D, where D has a part
shared by everyone (direction S, strength `common`) and a person-specific part
(strength `specific`). Both parts live in the range of a fixed projector
Pperp, so the alteration acts on a (P - K)-dimensional subspace.

The fixed population quantities (Apop, Bmat, Pperp, S) are drawn once from
seed 15000. Do not change the order of the random draws here: the committed
results depend on it.
"""
from dataclasses import dataclass

import numpy as np

from .linalg import singular_values, spectral_norm
from .sets import conformal_quantile

# Dimensions
P = 4        # number of regulated variables
K = 2        # dimension of the subspace the alteration leaves alone
NC = 3       # number of observed covariates driving g

# Person-level variation
SA = 0.15    # sd of person-level noise on the Jacobian
SG = 0.3     # sd of person-level noise on the input g

# Size of the alteration, relative to sigma_min(Apop)
KAPPA = 0.30

# Measurement noise on the observed alteration D-hat
SE = 0.01

POPULATION_SEED = 15000

# Rejection sampling gives up after this many attempts. With the parameters
# above a draw is accepted within a few tries; hitting the limit means the
# parameters make stable Jacobians practically impossible.
MAX_TRIES = 10_000


@dataclass(frozen=True)
class Population:
    Apop: np.ndarray    # population Jacobian
    Bmat: np.ndarray    # covariate loadings on g
    Pperp: np.ndarray   # projector onto the altered subspace
    S: np.ndarray       # shared alteration direction, unit spectral norm
    sigma0: float       # sigma_min(Apop), sets the scale of D


def random_unit_alteration(rng, Pperp):
    """Random matrix in the range of Pperp, scaled to unit spectral norm."""
    Z = Pperp @ rng.standard_normal((P, P))
    return Z / spectral_norm(Z)


def build_population(seed=POPULATION_SEED):
    g0 = np.random.default_rng(seed)
    for _ in range(MAX_TRIES):
        Apop = -(1.2 * np.eye(P) + 0.25 * g0.standard_normal((P, P)))
        if np.all(np.linalg.eigvals(Apop).real < -0.4):
            break
    else:
        raise RuntimeError("no stable population Jacobian after %d tries" % MAX_TRIES)
    Bmat = g0.standard_normal((P, NC)) * 0.5
    Lq, _ = np.linalg.qr(g0.standard_normal((P, K)))
    Pperp = np.eye(P) - Lq @ Lq.T
    sigma0 = singular_values(Apop)[-1]
    S = random_unit_alteration(g0, Pperp)
    return Population(Apop=Apop, Bmat=Bmat, Pperp=Pperp, S=S, sigma0=sigma0)


POPULATION = build_population()


def alteration_strengths(theta_deg, kappa=KAPPA):
    """Split the alteration size kappa into (common, specific) parts.

    cos(theta)^2 is the share of the squared alteration that everyone has in
    common: theta = 0 means a purely shared alteration, 90 a purely individual one.
    """
    th = np.deg2rad(theta_deg)
    return kappa * np.cos(th), kappa * np.sin(th)


def draw_person(rng, common, specific, pop=POPULATION):
    """Draw one person.

    Returns a dict with keys
      c   covariates (NC,)
      A   true Jacobian
      g   input
      D   true alteration, so A' = A + D
      Ap  altered Jacobian A'
      m0  true reference state, -A^-1 g
    """
    cov = rng.standard_normal(NC)
    for _ in range(MAX_TRIES):
        A = pop.Apop + SA * rng.standard_normal((P, P))
        if np.all(np.linalg.eigvals(A).real < -0.3):
            # Draw order matters: the unit alteration first, then its scale.
            D = pop.sigma0 * (common * pop.S
                              + specific * random_unit_alteration(rng, pop.Pperp) * rng.uniform(0.5, 1.5))
            Ap = A + D
            if singular_values(Ap)[-1] > 1e-3 and np.linalg.eigvals(Ap).real.max() < -0.05:
                break
    else:
        raise RuntimeError("no acceptable person after %d tries (common=%g, specific=%g)"
                           % (MAX_TRIES, common, specific))
    g = 1.6 + pop.Bmat @ cov + SG * rng.standard_normal(P)
    return dict(c=cov, A=A, g=g, D=D, Ap=Ap, m0=-np.linalg.solve(A, g))


def observe_alterations(rng, people):
    """Attach a noisy measurement Dh = D + SE * noise to each person (in place)."""
    for q in people:
        q["Dh"] = q["D"] + SE * rng.standard_normal((P, P))


@dataclass(frozen=True)
class Cohort:
    """Quantities calibrated on a reference cohort."""
    Dbar: np.ndarray   # mean observed alteration in the estimation half
    rho: float         # conformal radius for ||D|| (plug-in / norm-class set)
    eps: float         # conformal radius for ||D - Dbar|| (centred set)
    estimation: list
    calibration: list


def calibrate_cohort(rng, common, specific, n_est, n_cal, alpha):
    """Draw an estimation and a calibration sample and compute Dbar, rho, eps."""
    est = [draw_person(rng, common, specific) for _ in range(n_est)]
    cal = [draw_person(rng, common, specific) for _ in range(n_cal)]
    observe_alterations(rng, est + cal)
    Dbar = np.mean([q["Dh"] for q in est], axis=0)
    rho = conformal_quantile(np.array([spectral_norm(q["Dh"]) for q in cal]), alpha)
    eps = conformal_quantile(np.array([spectral_norm(q["Dh"] - Dbar) for q in cal]), alpha)
    return Cohort(Dbar=Dbar, rho=rho, eps=eps, estimation=est, calibration=cal)
