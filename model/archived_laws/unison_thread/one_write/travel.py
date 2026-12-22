"""Causal budgets from the observed loop under a spherical placement."""

import json
import sys
from math import sqrt, pi, asinh, expm1
from pathlib import Path
import numpy as np
from ...unison.round_screen import geometry
from . import read, settle as s


def chords(xyz):
    """A separating axis gives a lower bound between the full radial patches."""
    centers = xyz.sum(axis=1)
    centers /= np.linalg.norm(centers, axis=1)[:, None]
    direction = centers[:, None, :] - centers[None, :, :]
    norm = np.linalg.norm(direction, axis=-1)
    valid = norm > 1e-10
    direction /= np.where(valid, norm, 1)[:, :, None]
    lower = np.min(np.einsum("ijk,itk->ijt", direction, xyz), axis=-1)
    # Both caps must be in the positive hemisphere about their own axis.
    # Unit normalization can only increase that signed component.
    chord = np.where(valid & (lower > 0) & (lower.T > 0), lower + lower.T, 0.0)
    if np.any(chord > norm + 1e-12):
        raise ArithmeticError("invalid support")
    return np.maximum(chord - 1e-9, 0.0)


def cost(chord, w, k):
    if k == 0:
        return w * chord
    return 2 * np.arcsinh(k * w * chord / 2) / k


def path(matrix):
    """Best lower bound from an ordered subsequence of visited stations."""
    n = len(matrix)
    v = np.zeros(n)
    prev = [0]
    for i in range(1, n):
        costs = v[:i] + matrix[:i, i]
        j = int(np.argmax(costs))
        prev.append(j)
        v[i] = costs[j]
    keep = [n - 1]
    while keep[-1]:
        keep.append(prev[keep[-1]])
    return float(v[-1]), keep[::-1]


def root(f):
    """Lower bracket for the first crossing of an increasing function."""
    a, b = 0.0, 1.0
    if f(a) >= 0:
        return 0.0
    while f(b) < 0:
        b *= 2
        if b > 1e7:
            raise ArithmeticError("no root")
    for _ in range(55):
        m = (a + b) / 2
        if f(m) < 0:
            a = m
        else:
            b = m
    return max(0.0, a - 1e-8)


def bound(info, route, floor):
    n = len(info["faces"])
    radius = sqrt(3 * sqrt(3) * n / (8 * pi))
    w = float(floor) - 1e-8
    ring = route + [route[0]]
    tri = np.array(info["faces"])[ring]
    xyz = geometry.chart(info["faces"]).xyz[tri]
    c = chords(xyz)
    far = c[0, len(route) // 2]
    direct = float(2 * w * far)
    all_flat, via = path(cost(c, w, 0))
    h = root(lambda h: (expm1(h) / h if h else 1) - direct)
    k2 = root(lambda k: 1 - 2 * cost(far, w, k))
    k = root(lambda k: 1 - path(cost(c, w, k))[0])
    length, active = path(cost(c, w, k))
    finite = [float(c[i, j]) for i, j in zip(active, active[1:])]
    # A static model with a sufficiently high central lapse can fit the
    # ordered visits. Use the nominal area, and even bound each leg by
    # the worst-case diameter. This is a timing comparison only.
    large = 1.0
    while len(route) * 2 * asinh(large * radius) / large >= 1:
        large *= 2
    out = dict(
        far_chord=float(far),
        W=w,
        unit_lapse_flat_round=direct,
        all_flat=all_flat,
        flat_via=[ring[i] for i in via],
        min_time_contraction_exponent=h,
        static_k_far=k2,
        static_k_all=k,
        near_boundary_budget=length,
        via=[ring[i] for i in active],
        legs=finite,
        required_chord_at_unit_lapse=1 / (2 * w),
        max_radius_if_flat=float(1 / (2 * far)) if far > 0 else None,
        cost_at_k1=path(cost(c, w, 1))[0],
        example=dict(
            k=large,
            W=radius,
            central_lapse=sqrt(1 + (large * radius) ** 2),
            loop_time_cap=len(route) * 2 * asinh(large * radius) / large,
        ),
    )
    # Bound physical lapse from the spatial restriction alone, or vice versa.
    out["tradeoff"] = {
        str(curve): path(cost(c, w, curve))[0] for curve in (0, 0.25, 1, 2, 5, 10)
    }
    return out


def report(root_dir):
    if s.digest(root_dir / "manifest.json") != s.digest(s.HERE / "manifest.json"):
        raise ValueError("changed records")
    estimates = json.loads((s.HERE / "scale.json").read_bytes())
    result = {}
    for level in (1, 2, 3):
        case, info, _ = read.check(f"L{level}-11", root_dir)
        result[str(level)] = bound(
            info, case["ring"], estimates[str(level)]["radius_floor"]
        )
    return result


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
