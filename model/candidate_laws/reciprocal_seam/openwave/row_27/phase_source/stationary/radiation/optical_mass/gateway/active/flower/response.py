"""All-age pulse and packet comparison for two coherent, equal-work words."""

import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from ..mixed import response as m
from . import word

HERE = Path(__file__).resolve().parent
P = word.P
FLOWER = word.FLOWER
SOURCES = word.SOURCES
H, K, S, C = m.H, m.K, m.S, m.C
Z = 16 / K
END = 352
CENTRES = np.array(
    [[16, 0], [32, 0], [48, 0], [64, 0], [12, 12], [20, 20], [28, 28], [36, 36]]
)


@lru_cache(None)
def quad(n):
    x, w = roots_legendre(n)
    return np.pi * (x + 1) / 4, np.pi * w / 4


def visibility(n=144):
    """Blank one-unit visibility of the entire receiver shape, on the plane."""
    # Average even periodic symbol in horizontal p and vertical eta.
    # For pi/2 ≤ p/2 ≤ pi reflect p to 2pi-p, eta to pi-eta.
    u, wu = quad(n)
    c = np.cos(u)[:, None]
    lam = 8 - 4 * c * (c + np.cos(2 * u))
    return np.exp(
        -np.sum(np.outer(wu, wu) * np.sqrt(lam / (1 - lam / 36)) * (8 - lam) ** 2)
        * 4
        / (np.pi**2 * 72)
    )


def axis(n=64):
    u, w = quad(n)
    c = np.cos(u)[:, None]
    lam = 8 - 4 * c * (c + np.array([1, -1]))
    sinus = H * np.sqrt(lam * (1 - lam / 36))
    base = lam**2 / (2 * c * sinus) * (8 - lam) ** 2 / (8 * np.pi**2)
    return dict(
        both=2 * w @ (base * (8 - lam) ** 2).sum(axis=1),
        double=8 * w @ base.sum(axis=1),
    )


def power(points, n):
    """Plane sine Parseval, reduced to real integrals over stiffness and abscissa."""
    x, y = points.reshape(-1, 2).T
    u, xx = np.unique(abs(2 * x + y), return_inverse=True)
    v, yy = np.unique(abs(y), return_inverse=True)
    t, weights = quad(n)
    s2 = np.sin(t) ** 2
    result = np.zeros((2, len(x)))
    for low, span in [(0, 8), (8, 1)]:
        for lam, w in zip(low + span * s2, weights * span * np.sin(2 * t), strict=True):
            z = np.sqrt(9 - lam)
            lo = ((lam - 8) / (2 * (1 + z))) ** 2
            hi = ((1 + z) / 2) ** 2
            c2 = lo + (min(hi, 1) - lo) * s2
            c = np.sqrt(c2)
            measure = 2 * weights / np.sqrt(c2 * (max(hi, 1) - c2))
            abc = np.arccos(c)
            eta = np.arccos(np.clip((8 - lam) / (4 * c) - c, -1, 1))
            angular = (np.cos(np.outer(u, abc)) * measure) @ np.cos(np.outer(eta, v))
            rho = lam / (2 * np.pi**2 * H) * angular[xx, yy]
            domega = H / (2 * np.sqrt(lam * (1 - lam / 36)))
            sq = 0.5 * np.pi * w * domega * (8 - lam) ** 2 * rho**2
            result[0] += sq * (8 - lam) ** 2
            result[1] += 4 * sq
    return dict(zip(SOURCES, result.reshape(2, *points.shape[:-1]), strict=True))


def stream(source):
    joint = {}
    for (a, b), w in FLOWER.items():
        for (i, j), z in source.items():
            p = i - a, j - b
            joint[p] = joint.get(p, 0) + z * w
    return joint


def tape(points, source, end=END):
    first = P.lap(stream(source))
    side = max(abs(x) for xy in first for x in xy)
    initial = np.zeros((2 * side + 1,) * 2)
    for (i, j), w in first.items():
        initial[i + side, j + side] = -H * w
    return m.a.passive.t.f.lens.history(initial, end, points)


def observer():
    sites, psi = m.a.gate.packet()
    pos = {tuple(p): i for i, p in enumerate(sites)}
    scores = np.zeros((len(sites), 2))
    for j, p in enumerate(sites):
        for d in m.a.gate.SIDES:
            k = pos.get(tuple(p + d))
            if k is not None:
                link = psi[j] * psi[k] * (d @ m.a.gate.BASIS)
                scores[k] += link
                scores[j] -= link
    return sites, psi, scores


def diagonal(n=64):
    sites, _, scores = observer()
    axis = np.array([np.sqrt(3) / 2, 0.5])
    dx = sites @ m.a.gate.BASIS @ axis
    dy = sites[:, 0] - sites[:, 1]
    weights = (scores @ axis) * dx
    weights /= weights.sum()
    p, g = quad(n)
    total = np.zeros(2)
    for upper in (False, True):
        if not upper:
            v = np.cos(2 * p)
            lam = 4 - 4 * v
            second = 4 * (v + 2)
            mode = 1
            quadrature = g * 2
        else:
            v = np.cos(p + np.pi / 2)
            angle = np.arccos(-v / 2)
            lam = 8 + v * v
            second = 8 * (1 - v * v / 4)
            mode = 4 * np.cos(np.outer(angle, dy)) ** 2 @ weights
            quadrature = g
        base = (
            4
            * (np.sqrt(3) / 2)
            * lam**2
            * 2
            / (second * H * np.sqrt(lam * (1 - lam / 36)))
            / (8 * np.pi**2)
        )
        total += np.array(
            [
                quadrature @ (base * mode * (8 - lam) ** 4),
                quadrature @ (base * mode * (8 - lam) ** 2 * 4),
            ]
        )
    return dict(zip(SOURCES, total, strict=True))


def read():
    sites, psi, scores = observer()
    points = CENTRES[:, None, :] + sites
    xy = CENTRES @ m.a.gate.BASIS
    r = np.linalg.norm(xy, axis=1)
    direction = xy / r[:, None]
    radial = direction @ scores.T
    U = (scores.T @ (sites @ m.a.gate.BASIS))[0, 0]
    V = visibility()
    norm = H * C * S * S * V**16 / (m.CHOICES**2 * len(sites))
    hi = power(points, 224)
    lo = power(points, 176)
    coeff = axis()
    diag = diagonal()
    work = 24 * H * S * 16 / (2 * K * m.CHOICES)
    cases = {}
    for name, source in SOURCES.items():
        words = [word.run(j, name) for j in range(3)]
        g = tape(points, source)
        exact = 2 * np.sin(0.5 * Z * g) ** 2
        short = np.sum(exact, axis=0)
        tail = hi[name] - np.sum(g * g, axis=0)
        err = abs(hi[name] - lo[name])
        main = -norm * Z**2 / 2 * U * coeff[name]
        rows = []
        for k, pos in enumerate(CENTRES):
            factor = norm * r[k] ** 2
            diff = factor * radial[k]
            finite = diff @ short[k]
            total = finite + 0.5 * Z**2 * diff @ tail[k]
            expected = main if pos[1] == 0 else main * diag[name] / coeff[name]
            rows.append(
                dict(
                    centre=pos.tolist(),
                    radius=r[k],
                    sum_through_end=finite,
                    all_age=total,
                    quadrature_shift=0.5 * Z**2 * (abs(diff) @ err[k]),
                    cosine_bound=Z**4 / 24 * (abs(diff) @ tail[k] ** 2),
                    min_tail=tail[k].min(),
                    relative=total / expected,
                )
            )
        cases[name] = dict(
            words=words,
            axis_power=coeff[name],
            diagonal_power=diag[name],
            axis_motion=main,
            axis_per_work=main / work,
            diagonal_motion=main * diag[name] / coeff[name],
            diagonal_per_work=(main / work) * diag[name] / coeff[name],
            records=rows,
        )
    return dict(
        lags=END,
        visibility=V,
        axes_weight=U,
        work=work,
        cases=cases,
        shape_ratio=coeff["both"] / coeff["double"],
    )


def check(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            check(x[k], y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            check(a, b)
    elif isinstance(x, int):
        assert x == y
    else:
        np.testing.assert_allclose(x, y, rtol=1e-8, atol=1e-15)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = read()
    if args.verify:
        check(data, json.loads((HERE / "readings.json").read_text()))
        print("Verified native words, all-age fluence and the two marker bearings.")
    else:
        print(json.dumps(data, allow_nan=False, indent=2))
