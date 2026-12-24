"""One detector comparison against all monotone losses in a fixed envelope."""

import numpy as np


def envelope(coefficient, eigenvalue):
    """Cover every lost fraction decreasing from <= 1 to >= 1/8."""
    # Sum (nearly) degenerate eigenspaces before taking extrema. A term
    # mu/(x+mu) changes by at most dx/(4*x) on [x,x+dx].
    starts = np.r_[0, np.flatnonzero(np.diff(eigenvalue) > 1.0e-10) + 1]
    rep = np.maximum.accumulate(
        np.where(np.isin(np.arange(len(eigenvalue)), starts), eigenvalue, 0.0)
    )
    mode = coefficient / eigenvalue
    pad = abs(mode) @ ((eigenvalue - rep) / (4 * rep))
    prefix = np.cumsum(np.add.reduceat(mode, starts, axis=1), axis=1)
    fixed = prefix[:, -1] / 8
    return np.column_stack(
        (
            fixed + 7 / 8 * prefix.min(axis=1, initial=0) - pad,
            fixed + 7 / 8 * prefix.max(axis=1, initial=0) + pad,
        )
    )


def interval(z, limits):
    """Attainable interference term, allowing any phase in each closed range."""
    a, b = limits.T + np.angle(z)
    if np.any(a > b):
        raise ValueError("Reversed phase interval")
    x, y = np.cos(a), np.cos(b)
    maximum = np.ceil(a / (2 * np.pi)) <= np.floor(b / (2 * np.pi))
    minimum = np.ceil((a - np.pi) / (2 * np.pi)) <= np.floor((b - np.pi) / (2 * np.pi))
    return abs(z) * np.where(minimum, -1, np.minimum(x, y)), abs(z) * np.where(
        maximum, 1, np.maximum(x, y)
    )


def score(c, z, y, limits, slip):
    near = np.clip(z.real, *interval(z, limits))
    w = z.real - near
    size = float(np.linalg.norm(w))
    if not size > np.finfo(float).eps * max(1.0, np.linalg.norm(z)):
        return dict(unresolved=True)
    err = slip * abs(w).sum()
    return dict(
        contributing=int(np.count_nonzero(abs(w) > slip)),
        size=size,
        margin=float((w @ (y - c - near) - err) / size),
        native=float(max(0, abs(w @ (y - c - z.real)) - err) / size),
    )
