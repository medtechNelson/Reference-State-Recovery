"""Matrix helpers used throughout."""
import numpy as np


def singular_values(M):
    """Singular values of M, largest first."""
    return np.linalg.svd(M, compute_uv=False)


def smallest_singular_value(M):
    return singular_values(M)[-1]


def spectral_norm(M):
    """Operator 2-norm (largest singular value)."""
    return np.linalg.norm(M, 2)


def relative_error(estimate, truth):
    return np.linalg.norm(estimate - truth) / np.linalg.norm(truth)
