"""Conditional geometry of measured routes. The lapse and the paths are supplied."""

from collections import Counter
from math import acos, asin, ceil, cos, pi, sin, sqrt
import json

from flint import arb, ctx
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from ...unison_reply import front, packet
from . import runs, detour_runs, far_runs, patch, ratio


def radial_bounds():
    """All cap sizes allowed by the midpoint data. See CAP.md for the inequalities."""
    bins = []
    s = (arb.pi() * 2 / 5).sin()
    edges = [arb(k) / 1000 for k in (618, 700, 800, 900, 1000)]
    for lo, hi in zip(edges, edges[1:]):
        z = ((hi * s).asin() / 2).sin() / hi
        g = 4 * (z.asin() ** 2 - ((z * lo).asin() / lo) ** 2)
        if not g < arb("0.069"):
            raise ValueError("radial bound")
        bins.append(
            dict(
                x=[float(lo), float(hi)],
                z_upper=ratio.bounds(z)[1],
                g_upper=ratio.bounds(g)[1],
            )
        )
    alpha = ((5 - arb(5).sqrt()) / 10).sqrt().acos()
    r_min = 5 / (2 * arb.pi())
    ceiling = 6 * (1 - r_min**2 * ((alpha / 3) ** 2 - arb("0.069"))).sqrt()
    return dict(
        bins=bins,
        total_upper=ratio.bounds(ceiling)[1],
        radius_ratio_needed=ratio.bounds(arb("5.9919") / ceiling)[0],
    )


def leg_bound():
    """A lower sum for the travel time at the far end of the depth interval."""
    theta = (arb(5).sqrt() / 3).acos()
    radius = arb(19) / 20
    a = radius * 2 / arb(3).sqrt()
    vmax2 = arb(1) / 4 + (radius * theta) ** 2

    def sample(k):
        t = arb(k) / 32
        chi = arb.pi() / 3 - t * (1 - t) / (2 * a)
        speed2 = (1 - 2 * t) ** 2 / 4 + (a * theta * chi.sin()) ** 2
        return ((1 + 20 * (chi.cos() - arb(1) / 2)) * (1 - speed2)).sqrt()

    lower = sum(sample(k) for k in range(16)) / 16
    if not (vmax2 < 1 and sample(0) < 1 and lower > 1):
        raise ValueError("leg certificate")
    return dict(
        vmax2=ratio.bounds(vmax2)[1],
        lower_sum=ratio.bounds(lower)[0],
        wall_time=ratio.bounds((1 - (radius * theta) ** 2).sqrt()),
    )


def duration(h, coefficient=20.0):
    a, theta = 1.9 / sqrt(3), acos(sqrt(5) / 3)

    def rate(t):
        chi = pi / 3 - 4 * h * t * (1 - t) / a
        speed2 = (4 * h * (1 - 2 * t)) ** 2 + (a * sin(chi) * theta) ** 2
        return sqrt((1 + coefficient * (cos(chi) - 0.5)) * (1 - speed2))

    return quad(rate, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]


def moves(i, tape):
    """Trace both initial labels through every changed load, including the last."""
    words = front._words(i)
    paths = {11: [], 1: []}
    for block, order in zip(words, tape["lab"], strict=True):
        for start, route in paths.items():
            home = route[-1] if route else start
            slots = block[home]
            changed = np.flatnonzero(slots // 27 != slots // 3 % 3)
            if len(changed) > 1:
                raise ValueError("multiple transfers")
            if len(changed):
                other = int(order[home, changed[0]])
                (j,) = np.flatnonzero(order[other] == home)
                tail = block[other, j + 1 :]
                if np.any(tail // 27 != tail // 3 % 3):
                    raise ValueError("multiple transfers")
                home = other
            route.append(home)
    T = len(words)
    d = [11] * (T - 3) + [10, 15, 5]
    if T == 9 and paths[11][1] == 16:
        d[1] = 16
    if T in (10, 12) and paths[11][1] == 12:
        d[1:7] = [12, 17, 8, 17, 12, 11]
    if paths != {11: d, 1: [1] * (T - 3) + [5, 5, 15]}:
        raise ValueError("different route")
    return paths


def routes():
    chart = json.loads(patch.CHART.read_bytes())
    gram = np.asarray(chart["gram"])
    optical = json.loads(patch.OPTICAL.read_bytes())
    if chart["receipt"] != optical["archive"]["receipt"]:
        raise ValueError("different optical chart")
    bins = {}
    for row in optical["rows"]:
        if not row["lag"]:
            continue
        dist = 3.8 / sqrt(3) * asin(sqrt(3) / 2 * sin(row["angle"] * pi / 360))
        if ceil(dist) != row["lag"]:
            raise ValueError("onset")
        bins[str(row["angle"])] = row["n"]
    if sum(bins.values()) != 600:
        raise ValueError("missing visible rays")
    cases, edges, counts = {}, Counter(), Counter()
    faces = None
    for mod in (runs, detour_runs, far_runs):
        name = mod.BOOK.name
        cases[name] = packet.digest(mod.BOOK)
        for _, (i, t, h) in mod.load():
            if faces is None:
                faces = i["faces"]
            if i["faces"] != faces or np.flatnonzero(h[-1]).tolist() != [5, 15]:
                raise ValueError("chart or readout changed")
            for start, path in moves(i, t).items():
                counts[str(len(h))] += 1
                for src, dst in zip([start] + path[:-1], path, strict=True):
                    if src != dst:
                        edges[src, dst] += 1
    w = np.zeros((20, 12))
    for j, corners in enumerate(faces):
        w[j, corners] = 1
    g = w @ gram @ w.T
    errors = []
    for p, q in edges:
        if len(set(faces[p]) & set(faces[q])) != 2:
            raise ValueError("not adjacent")
        errors.append(abs(g[p, q] / sqrt(g[p, p] * g[q, q]) - sqrt(5) / 3))
    if max(errors) > 1.0e-12:
        raise ValueError("neighbour separation")
    return dict(
        receipts=cases,
        chart=packet.digest(patch.CHART),
        optical=packet.digest(patch.OPTICAL),
        signals=bins,
        hands=counts,
        transfers={f"{p}-{q}": edges[p, q] for p, q in sorted(edges)},
        max_cos_error=float(max(errors)),
    )


def report():
    with ctx.workprec(128):
        ceiling, example = radial_bounds(), leg_bound()
    h = brentq(lambda z: duration(z) - 1, 0, 1 / 8, xtol=1e-14)
    example.update(
        h=h,
        duration=duration(h),
        equal_lapse=duration(h, 0),
        end=duration(1 / 8),
        maximum_u=cos(pi / 3 - h * sqrt(3) / 1.9),
    )
    return dict(records=routes(), ceiling=ceiling, example=example)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
