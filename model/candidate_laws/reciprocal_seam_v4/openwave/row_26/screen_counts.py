"""Exact forward check and finite-resolution separation on a common port lattice."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import screen_inputs as src

OUT = Path(__file__).with_suffix(".json")


def terminal_counts(data):
    # Signed arrival is the end with positive increment. The charge order
    # and the order of the two optical marks need not agree.
    signs = np.asarray(data["signs"])
    if np.any(abs(signs[:, :, 2]) != 1) or np.any(signs[:, :, 2] != -signs[:, :, 3]):
        raise ValueError("Signed exchange")
    arrivals = np.where(signs[:, :, 2] > 0, signs[:, :, 0], signs[:, :, 1])
    labels = np.vstack((data["pairs"][0], arrivals))
    table = np.asarray(data["routes"])
    keys = np.searchsorted(table[:, 0], labels)
    if not np.array_equal(table[keys, 0], labels):
        raise ValueError("Missing route")
    routes = table[keys, 1:]
    # At this holder type all differences are zero-sum. Within a pair
    # only the two transverse port counts differ.
    if np.any(routes.sum(axis=2) != 1) or np.any(routes[:, 0, 2] != routes[:, 1, 2]):
        raise ValueError("Off the common plane")
    transverse = routes[:, :, 0] - routes[:, :, 1]
    if np.any(transverse[:, 0] == transverse[:, 1]):
        raise ValueError("Unresolved order")
    return routes[np.arange(len(routes))[:, None], transverse.argsort(axis=1)]


def panel(data):
    ends = terminal_counts(data)
    ix = [data["ids"].index(j) for j in data["refs"]]
    ref = np.concatenate([ends[ix], ends[ix[-1:], ::-1]])
    squares = ((ends[:, None] - ref) ** 2).sum(axis=3)
    ids = np.column_stack([data["columns"], data["reverse_last"]])
    lines = np.column_stack([ids.ravel(), np.sort(squares, axis=2).reshape(-1, 2)])
    return squares, ids, np.unique(lines, axis=0)


def fits(a, b, d, n, m, N, h):
    """Is the complex discrepancy below 1e-12? All operations on integers.

    The product of the two principal roots has negative imaginary part.
    Bound |z-R| by |z²-R²| / |Im z|. Here z=(a+i b)/d, R²=c/(p+i q).
    """
    u, v = n + N * (1 - h * h), m + N * (1 - h * h)
    y = 2 * N * h
    p, q = u * v - y * y, (u + v) * y
    c = (N + n) * (N + m)
    x, t = a * a - b * b, 2 * a * b
    re, im = x * p - t * q - d * d * c, x * q + t * p
    return b < 0 and (re * re + im * im) * 10**24 < b * b * d * d * (p * p + q * q)


def certificate():
    """Uniform exact bounds versus the rational witness (see paired_screen.md).

    h is the first lag divided by width. N is the squared width in units
    of the zero-sum port Gram factor. Neither need be rational in the rival.
    """
    # Each candidate within 1e-12 of the recorded ratio.
    dz = F(2, 10**12)
    floor = F(49, 100)
    # R_0^(-1/2)=1+i h, derivative modulus < 1.5 on this disk.
    assert 9 * floor**3 > 1
    dh = F(3, 2) * dz
    dt = 2 * dh
    dr = (2 + dh) * dh
    ds = dt + dr
    # Equal-arm calibration R on the six-count edge. b=Im(1/R).
    b = F(2 * 512, 512 + 6)
    db = dz / floor**2
    assert 2 - b - dt - db > 0
    dN = 6 * (2 * db + b * dt) / ((2 - b) * (2 - b - dt - db))
    # B=Im[(W-1)/s]/t, s=r+i t, W=R^-2.
    dw = 2 * dz / floor**3
    t = 2 - dt
    assert t > 0 and 5 > (2 + ds) ** 2
    # |s|>2 on the first-lag disk. The reference has |W|≤4.
    dB = dw / (2 * t) + 5 * (ds / (4 * t) + dt / (4 * t))
    low = F(16, 1000)
    assert F(169, 10000) - dB > low
    # S=u+v=Im(W)/(t B)-2r-2, P=uv=1/B-S-1.
    dS = dw / (t * low) + 4 * (dt / (2 * t * low) + dB / (t * low**2)) + 2 * dr
    dP = dB / low**2 + dS
    # At the witness S,P are nonnegative, less than 1/B.
    dsum = (512 + dN) * dS + dN / low
    dproduct = (512 + dN) ** 2 * dP + (1024 + dN) * dN / low
    assert max(dsum, dproduct) < 1
    return {
        key: float(v)
        for key, v in dict(
            lag=dh,
            square_unit=dN,
            product_coefficient=dB,
            integer_sum=dsum,
            integer_product=dproduct,
        ).items()
    }


def report(data=None):
    data = src.read() if data is None else data
    squares, ids, lines = panel(data)
    root = data["ids"].index(data["refs"][0])
    d = data["digits"]
    ratios = data["ratios"]
    i0, i1 = map(int, ids[root, :2])
    a, b = ratios[i0][:2]
    assert a == 0 and 2 * b == -d
    n, m = map(int, squares[root, 1])
    if n != m or n != 6:
        raise ValueError("Calibration edge")
    a, b = ratios[i1][:2]
    inv_im = F(-b * d, a * a + b * b)
    raw = n * inv_im / (2 - inv_im)
    # Try the nearby integer, then check it at every recorded complex value.
    N = round(raw)
    assert N == 512
    for i, n, m in lines.tolist():
        a, b, x, y = ratios[i]
        # Exact B and |R| bounds for the chosen first-lag witness.
        assert 10000 * N * N >= 169 * (N + n) * (N + m)
        assert 16 * ((N + n) * (N + m)) ** 2 >= (n * n + 4 * N * N) * (
            m * m + 4 * N * N
        )
        if not fits(a, b, d, n, m, N, 1) or not fits(x, y, d, n, m, N, 2):
            raise ValueError("Port count and paired response disagree")
    return dict(
        extract_sha256=src.EXTRACT,
        manifest_sha256=data["manifest_sha256"],
        first_anchor_scale=float(raw),
        witness=N,
        comparisons_per_lag=int(ids.size),
        distinct_checks_per_lag=len(lines),
        distinct_readouts=len(np.unique(ids)),
        error_less_than=1e-12,
        alternative_bounds=certificate(),
        scope="Integer planar squared counts forced up to order at the first lag within the registered class. The width need not be exactly the trial value.",
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
