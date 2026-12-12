"""Standing waves at exact triangular stiffness. Positions are axial face pairs."""

from functools import lru_cache
import numpy as np

H = 1 / 3
KAPPA = 18
BASIS = np.array([[1.0, 0.0], [0.5, np.sqrt(3) / 2]])
U = np.array([[1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]])
NP = 192
NA = 768


@lru_cache(None)
def modes(np_=NP, na=NA):
    t, w = np.polynomial.legendre.leggauss(np_)
    p = 0.5 + (3 / 8) * t
    w *= (1 - t * t) ** 6
    w /= w.sum()
    lam = 1.5 * p**2
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    a = 2 * np.pi * np.arange(na) / na
    direction = np.stack((np.cos(a), np.sin(a)), axis=1)
    projections = direction @ (BASIS.T @ U[:3].T)
    radial = np.broadcast_to(p[:, None], (np_, na)).copy()
    for _ in range(5):
        phase = radial[:, :, None] * projections
        error = 4 * np.sum(np.sin(phase / 2) ** 2, axis=2) - lam[:, None]
        radial -= error / (2 * np.sum(np.sin(phase) * projections, axis=2))
    k = radial[:, :, None] * (direction @ BASIS.T)
    return lam, w, theta, k


def angular(kx, harmonic):
    """Modes 0, ±1, 2 select radial, ± real and imaginary angular controls."""
    if not harmonic:
        return 1.0
    a = 2 * np.pi * np.arange(kx.shape[1]) / kx.shape[1]
    phase = np.cos(kx)
    d = (phase @ np.cos(4 * a)) / (phase @ np.cos(2 * a))
    assert np.all(d < 0)
    d = d[:, None]
    if harmonic in (-1, 1):
        return 1 + harmonic * (np.cos(4 * a) - d * np.cos(2 * a)) / (1 - d)
    if harmonic == 2:
        return 1 + (np.sin(4 * a) + d * np.sin(2 * a)) / (1 - d)
    raise ValueError(harmonic)


def profiles(xy, np_=NP, na=NA, harmonic=0):
    """(sites, spectral nodes) real cosine profiles for axial coordinates."""
    xy = np.asarray(xy, dtype=float).reshape(-1, 2)
    kx, ky = modes(np_, na)[3].transpose(2, 0, 1)
    weight = angular(kx, harmonic)
    out = np.empty((len(xy), np_))
    for start in range(0, len(xy), 8):
        block = xy[start : start + 8]
        u, v = block.T[:, :, None, None]
        out[start : start + len(block)] = (np.cos(u * kx + v * ky) * weight).mean(
            axis=-1
        )
    return out


def features(xy, t=0, np_=NP, na=NA, harmonic=0):
    """Raw excess (B,z) at axial sites, as rows against one N(0,I) vector."""
    lam, w, theta, _ = modes(np_, na)
    u = profiles(xy, np_, na, harmonic) * np.sqrt(w)
    co, si = np.cos(t * theta), np.sin(t * theta)
    b = np.column_stack((u * co, u * si))
    q = u * (np.sin(theta) / (H * lam))
    z = np.column_stack((q * si, -q * co)) + H * b / 2
    return b, z


def coefficient(np_=NP):
    """Horizontal 1/r coefficient from the two stationary contour points."""
    lam, w, _, _ = modes(np_, NA)
    k = 2 * np.arccos((np.sqrt(9 - lam) - 1) / 2)
    curvature = k * k * 3 * np.cos(k / 2) / (2 * np.sin(k) + 2 * np.sin(k / 2))
    return w @ (1 / (np.pi * curvature))
