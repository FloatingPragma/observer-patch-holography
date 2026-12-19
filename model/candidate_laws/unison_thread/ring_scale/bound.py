"""Necessary conditions for a particular physical interpretation of the trip."""

import json
from math import pi, sqrt, log1p, hypot, asinh
import numpy as np
from scipy.optimize import brentq
from ..one_write import travel
from . import pack, read, settle


def mode(mesh):
    # Linearized central polarization. The spectrum here is a stability
    # diagnostic of a proposed repeated step, never a particle reading.
    c, op = read.operator(mesh)
    w = c * np.sqrt(6 / np.abs(c).sum(0))
    h = w.T @ w
    vals, modes = np.linalg.eigh(h)
    # First eigenvalue after the constant, first triplet and next quintet.
    v = modes[:, 9]
    a = w @ v
    r = a @ (-op @ (c.T @ a)) / (a @ a)
    residue = np.linalg.norm(-op @ (c.T @ a) - r * a) / np.linalg.norm(a)
    if residue > 1e-9 or r < 0.37:
        raise ValueError("missing resolved mode")
    first = (1 / 3 - read.TOL) * (1 / 3 + 12 * pi - read.TOL)
    trace = 2 - first * r
    return dict(
        low=vals[:16].tolist(),
        peak=vals[-1],
        eigenvalue=r,
        residual=residue,
        limit=4 / r,
        first_extra_product=first,
        trace=trace,
        magnitude=(-trace + sqrt(trace**2 - 4)) / 2,
    )


def budget(n, chord, products):
    if not (0 < chord < sqrt(2)) or len(products) != 2 or min(products) <= 0:
        raise ValueError("invalid two-leg input")
    steps = [sqrt(8 * pi * sqrt(3) * p / n) for p in products]
    q = sum(steps)
    s = chord * sqrt(1 - chord**2 / 4)
    mono = q / (2 * s)
    free = q / (4 * log1p(chord / 2))
    return dict(
        steps=steps,
        total=q,
        chord=chord,
        flat_factor=2 * chord / q,
        monotone=mono,
        monotone_squared=mono**2,
        arbitrary=free,
        arbitrary_squared=free**2,
        minimum_static_compactness=1 - (q / (2 * chord)) ** 2,
        minimum_peak_speed_monotone_at_attractive_lapse=sqrt(1 - mono**2)
        if mono < 1
        else 0.0,
        minimum_peak_speed_any_at_attractive_lapse=sqrt(1 - free**2)
        if free < 1
        else 0.0,
    )


def degeneracy(chord, q, example):
    """Angular delay in units of proper time divided by instantaneous radius."""

    def cost(u):
        return 2 * asinh(chord * u / 2) / u if u else chord

    u = brentq(lambda z: 2 * cost(z) - q, 0.0, 10000.0)
    red = hypot(1, chord * u / 2) + chord * u / 2
    return dict(
        q=q,
        exposure=4 * log1p(chord / 2),
        mean_factor=4 * log1p(chord / 2) / q,
        angular_limit=u,
        flat_speed=u / hypot(1, u),
        static_F=1 / (1 + u * u),
        single_leg_proper_ratio=red**2,
        total_radius_ratio=red**4,
        minimum_weight_ratio=red**2 * (1 / 3 - read.TOL) / (1 / 3 + read.TOL),
        supplied_example=dict(
            u=example,
            coasting=example / hypot(1, example),
            radial_legs_in_q=2 * asinh(example) / example,
            log_radius_change_two=example * q,
        ),
    )


def trip(info):
    trace = json.loads((settle.ORIGINAL / "large-results.json").read_text())["trace"]
    if trace["A_bracket"] != [53, 55] or [trace["A"], trace["B"]] != [397, 440]:
        raise ValueError("wrong route")
    faces = info["faces"]
    pair = np.array(faces)[[397, 440]]
    xyz = travel.geometry.chart(faces).xyz[pair]
    c = travel.chords(xyz)[0, 1]
    if abs(c - trace["support"]) > 1e-10:
        raise ValueError("changed placement")
    # Unbroken carrier of the vacancy, using both ends of every transfer.
    obs = pack.load()["original"]
    stops = [[397, 394, 441], [441, 443, 440, 392, 395, 394, 397]]
    for t, line in enumerate(stops, 54):
        labels = obs["lab"][t - pack.FIRST]
        words = obs["words"][t - pack.FIRST]
        prev = -1
        for a, b in zip(line, line[1:]):
            (i,) = np.flatnonzero(labels[a] == b)
            (j,) = np.flatnonzero(labels[b] == a)
            if i <= prev or words[a, i] != 12 or words[b, j] != 28:
                raise ValueError("changed trip")
            prev = j
    return c, stops


def report():
    info = json.loads((pack.VIEW / "chart.json").read_bytes())
    n = len(info["faces"])
    c, stops = trip(info)
    rows = read.report()
    products = []
    for row in rows.values():
        m = row["measurement"]
        if max(abs(d - 1 / 3) for d in [*m["d"], m["force"]]) > read.TOL:
            raise ValueError("uncalibrated step")
        products.append(max(m["bd"]))
    padded = budget(n, 0.1365708, [(1 / 3 + read.TOL) ** 2] * 2)
    if c < padded["chord"]:
        raise ValueError("wrong rounding")
    # A supplied static example, with one period per write.
    k = 128.0
    radius = sqrt(3 * sqrt(3) * n / (8 * pi))
    cap = 2 * asinh(k * radius) / k
    return dict(
        stops=stops,
        mode=mode(pack.layout()),
        observed=budget(n, c, products),
        rounded=padded,
        paired_charts=degeneracy(padded["chord"], 0.122944, k * radius),
        example=dict(
            k=k,
            radius=radius,
            center=hypot(1, k * radius),
            compactness=1 - 1 / (1 + (k * radius) ** 2),
            leg_cap=cap,
            period_caps=[(len(line) - 1) * cap for line in stops],
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
