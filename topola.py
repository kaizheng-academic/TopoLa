"""TopoLa for dense cell-by-feature or cell-by-cell matrices (Eqs. 2, 3, 8)."""
import numpy as np


def _decompose(matrix, lam):
    """Return thin SVD factors and the regularized spectral weights."""
    x = np.asarray(matrix)
    if x.ndim != 2 or x.size == 0 or x.dtype.kind not in "fiub":
        raise ValueError("matrix must be a nonempty real numeric matrix")
    x = np.asarray(x, dtype=np.float64)
    if not np.isfinite(x).all():
        raise ValueError("matrix must be finite")
    if not np.isscalar(lam) or isinstance(lam, (bool, np.bool_)) or not np.isrealobj(lam):
        raise ValueError("lam must be a positive real scalar")
    lam = float(lam)
    if not np.isfinite(lam) or lam <= 0:
        raise ValueError("lam must be positive and finite")
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    # hypot avoids squaring large singular values before normalization.
    weights = (s / np.hypot(s, np.sqrt(lam))) ** 2
    return u, s, vt, weights


def topola_distance(matrix, lam):
    """Return the n-by-n matrix of TLd scores for n input rows."""
    u, _, _, weights = _decompose(matrix, lam)
    return (u * weights) @ u.T


def topoconv(matrix, lam):
    """Aggregate rows using TLd without materializing the n-by-n kernel."""
    u, s, vt, weights = _decompose(matrix, lam)
    return (u * (s * weights)) @ vt
