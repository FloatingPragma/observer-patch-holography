"""Predict the final raw centre using a travelling-mode projection, no long replay."""

from pathlib import Path
from math import sqrt
import json

import mpmath as mp
import numpy as np

from ...research.free_records.box import cli
from ..local_energy.binding import apparatus
from . import invariant, trio

SIZE = 256
SWEEPS = 50
SHIFT = 32


def project(taper, modes, *, window=False):
    # A 256-cell periodic copy is exact for the norm in question. Use only
    # 33 of its disjoint projected string modes, bounding all else by unitarity.
    # Use a private high-precision context so rounding of the projected
    # weight stays well below one part per million in the norm bound.
    iv = type(mp.iv)()
    iv.dps = 32
    a2 = sum(t * t for t in taper)
    b2 = sum(x * x + y * y for x, y in modes.values())

    def parameters(j):
        delta = 2 * iv.pi * j / SIZE
        c = 3 * iv.sin(delta / 2) / iv.cos(delta / 2)
        t = (1 + iv.sqrt(10 + c * c) - c) / 2
        h = -1.5 + 1j * t
        eigen = h * (h + 3 - 1j) / ((h + 3) * (h - 1j))
        return delta, t, h, eigen

    centre = parameters(0)[3]
    carrier = centre**SWEEPS
    penalties = [iv.mpf(0) for _ in range(SWEEPS + 1)]
    weight = iv.mpf(0)
    drift = iv.mpf(0)
    for j in range(-16, 17):
        delta, t, h, eigen = parameters(j)
        e = iv.cos(delta) - 1j * iv.sin(delta)
        poly = iv.mpf(0)
        for a in reversed(taper):
            poly = poly * e + a
        r = (h + 3 - 1j) / (h + 3)
        u = [(h + i) / (h + 3) for i in range(3)]
        v = [(h + i - 1j) / (h + 3 - 1j) for i in range(3)]
        factors = {}
        for i in (1, 2):
            for parity in (0, 1):
                value = iv.mpf(1)
                for g in range(0, trio.CUT, 2):
                    factors[i, parity, g] = value
                    factors[i, parity, g + 1] = value * (v[i] if parity else u[i])
                    value = value * u[i] * v[i]
        start = {(x, p): (v[0] if x else 1) * r**p for x in (0, 1) for p in range(4)}
        overlap = iv.mpf(0)
        for (x, y, z), (a, b) in modes.items():
            f = (
                start[x, x + y % 2 + z % 2]
                * factors[1, x, y - x - 1]
                * factors[2, y % 2, z - y - 1]
            )
            overlap += f * complex(a, -b)
        norm2 = (1 + abs(r) ** 2) * ((2.25 + (t - 1) ** 2) / 2) ** 2
        w = abs(poly) ** 2 * abs(overlap) ** 2 / (SIZE * a2 * b2 * norm2)
        weight += w
        if window:
            for m in range(SWEEPS + 1):
                cells = round(m / sqrt(10))
                penalties[m] += w * abs(eigen**m - centre**m * e**cells) ** 2
        drift += w * abs(eigen**SWEEPS - carrier * e ** (SHIFT // 2)) ** 2
    assert weight > 0.9992 and drift < 0.00004
    assert drift + 4 * (1 - weight) < 0.057**2
    if window:
        bounds = []
        for penalty in penalties:
            err = iv.sqrt(penalty + 4 * (1 - weight))
            upper = (int(float(err.b) * 1000000) + 1) / 1000000
            assert err < upper
            bounds.append(upper)
        return bounds
    return float(weight.mid), float(drift.mid)


def translated(priority, taper, modes, shift=SHIFT):
    # Only the 17 preparation layers act on the translated template. Store
    # left index and two gaps. Neither boundary is touched by the support.
    prefix, parity = invariant.align(priority)
    n = len(priority) + 1
    size = trio.CUT + 2 * len(prefix) + 2
    assert len(prefix) == 17 and parity == 0
    a, b, c = np.array(list(modes)).T
    w = np.array([complex(*t) for t in modes.values()])
    psi = np.zeros((n, size, size), complex)
    for k, t in enumerate(taper):
        psi[a + trio.FIRST + 2 * k + shift, b - a - 1, c - b - 1] = w * t * (-1) ** k
    psi = psi.ravel()
    psi /= np.linalg.norm(psi)
    x, g, h = np.indices((n, size, size), dtype=np.int32).reshape(3, -1)
    y = x + g + 1
    z = y + h + 1
    for layer in reversed(prefix):
        live = np.zeros(n + 2 * size + 1, dtype=bool)
        live[layer] = True
        for loc, ok, delta in [
            (x, g > 0, size * size - size),
            (y, (g + 1 < size) & (h > 0), size - 1),
            (z, h + 1 < size, 1),
        ]:
            i = np.flatnonzero(live[loc] & ok)
            j = i + delta
            d = (psi[i] - psi[j]) * (0.5 - 0.5j)
            psi[i] -= d
            psi[j] += d
    p = abs(psi) ** 2
    assert abs(p.sum() - 1) < 1e-12
    X = (x + y + z) / 3
    mean = float(np.sum(X * p))
    return (
        mean,
        float(np.sqrt(np.sum((X - mean) ** 2 * p))),
        float(np.sum(p[(g < 10) & (h < 10)])),
    )


def read(mounted=False):
    chart = apparatus(mounted)
    taper, modes = trio.prepare()
    weight, drift = project(taper, modes)
    center, sigma, close = translated(chart["priority"], taper, modes)
    radius = 2 * (sigma + 0.001) * 0.057 + max(center, 456 - center) * 0.057**2 + 0.001
    floor = 1 - (sqrt(1 - close + 1e-6) + 0.057) ** 2
    target = json.loads(Path(__file__).with_name("release.json").read_bytes())
    first, last = target["registered"][0], target["registered"][-1]
    assert target["source_sha256"] == trio.read()["source_sha256"]
    assert abs(last["center"] - center) < radius
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        source_sha256=target["source_sha256"],
        speed_per_sweep=2 / sqrt(10),
        sweeps=SWEEPS,
        shift=SHIFT,
        projection=weight,
        dispersion_squared=drift,
        predicted_center=center,
        template_spread=sigma,
        radius=radius,
        shifted_close=close,
        close_floor=floor,
        observed_close=last["gaps_below"]["10"],
        first_center=first["center"],
        registered_center=last["center"],
        free_center=target["free"][-1]["center"],
        whole_center=target["whole"][-1]["center"],
        measured_per_sweep=(last["center"] - first["center"]) / SWEEPS,
    )


if __name__ == "__main__":
    cli(read, __file__)
