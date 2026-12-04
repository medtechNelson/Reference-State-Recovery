"""Set-valued estimation of the reference state.

For one person we observe the altered Jacobian A' = A + D and the input g. The
reference state solves A m0 + g = 0. If the unknown alteration satisfies
||D|| <= rho (spectral norm), then m0 lies in the ellipsoid

    { m : ||A' m + g|| <= rho ||m|| }
  = { m : (m - c)' L (m - c) <= R2 },  L = A'A' - rho^2 I,  c = -L^-1 A' g,

which is bounded when rho < sigma_min(A'). The same construction applied to
the centred matrix A' - Dbar with radius eps gives the cohort-centred set.
"""
from typing import NamedTuple, Optional

import numpy as np

from .linalg import smallest_singular_value


class Ellipsoid(NamedTuple):
    """{m : (m - centre)' L (m - centre) <= R2}. L_inv is cached for convenience."""
    centre: np.ndarray
    R2: float
    L: np.ndarray
    L_inv: np.ndarray

    @property
    def is_empty(self):
        return self.R2 < 0

    def coordinate_ranges(self):
        """Exact range of each coordinate over the ellipsoid (Prop 3 i).

        Returns an array of shape (p, 2) with the lower and upper bound per row.
        Raises ValueError for an empty ellipsoid (R2 < 0).
        """
        if self.is_empty:
            raise ValueError("ellipsoid is empty (R2 < 0); it has no coordinate ranges")
        half = np.sqrt(self.R2 * np.diag(self.L_inv))
        return np.column_stack([self.centre - half, self.centre + half])

    def boundary_2d(self, idx, n_points=200):
        """Points on the boundary of the projection (shadow) onto coordinates idx."""
        if self.is_empty:
            raise ValueError("ellipsoid is empty (R2 < 0); it has no boundary")
        S = np.ix_(idx, idx)
        C = np.linalg.inv(self.L_inv[S])
        w, V = np.linalg.eigh(C)
        t = np.linspace(0, 2 * np.pi, n_points)
        circle = np.c_[np.cos(t), np.sin(t)] * np.sqrt(self.R2)
        return self.centre[idx] + circle @ (V @ np.diag(1 / np.sqrt(w))).T


def conformal_quantile(scores, alpha):
    """Split-conformal quantile: the ceil((1-alpha)(n+1))-th smallest score.

    Returns inf when n is too small for the requested level.
    """
    n = len(scores)
    k = int(np.ceil((1 - alpha) * (n + 1)))
    if k > n:
        return np.inf
    return np.sort(scores)[k - 1]


def ellipsoid(Ap, g, rho) -> Optional[Ellipsoid]:
    """Confidence set for m0 given A' (or the centred A' - Dbar), g and radius rho.

    Returns None when rho >= sigma_min(Ap): the set is then unbounded and
    every point is treated as inside it.
    """
    if rho >= smallest_singular_value(Ap) * (1 - 1e-9):
        return None
    p = Ap.shape[0]
    L = Ap.T @ Ap - rho**2 * np.eye(p)
    L_inv = np.linalg.inv(L)
    c = -L_inv @ Ap.T @ g
    R2 = c @ L @ c - g @ g
    return Ellipsoid(c, R2, L, L_inv)


def contains(e: Optional[Ellipsoid], m, tol=1e-12):
    """Is m inside the set? An unbounded set (None) contains everything."""
    if e is None:
        return True
    d = m - e.centre
    return bool(e.R2 >= 0 and d @ e.L @ d <= e.R2 + tol)


def project(x, e: Optional[Ellipsoid], n_bisect=200):
    """Euclidean projection of x onto the ellipsoid.

    Solves for the Lagrange multiplier mu >= 0 by bisection in the eigenbasis
    of L. An unbounded set (None) returns x unchanged; an empty ellipsoid
    (R2 < 0) returns its centre.
    """
    if e is None:
        return x
    if e.is_empty:
        return e.centre
    if contains(e, x, tol=0.0):
        return x
    w, V = np.linalg.eigh(e.L)
    z = V.T @ (x - e.centre)

    def excess(mu):
        return np.sum(w * z**2 / (1 + mu * w) ** 2) - e.R2

    lo, hi = 0.0, 1.0
    while excess(hi) > 0:
        hi *= 2
    for _ in range(n_bisect):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if excess(mid) > 0 else (lo, mid)
    mu = (lo + hi) / 2
    return e.centre + V @ (z / (1 + mu * w))
