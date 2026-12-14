"""Timing a travelling coincidence fringe on the archived Level 202 guide."""

from hashlib import sha256
import json
from math import asin, pi, sin, hypot

import numpy as np

from .gap_mass import inertia, guide, cli

ANCHOR = 640
GUARD = 20
Q = pi / 4
UNIT = 10**12


def arms(n, direction):
    k = (pi - Q) / 2
    lo = inertia.parameter(n, k, False)
    hi = 1 - inertia.parameter(n, k, True)
    return (lo, hi) if direction == 1 else (1 - lo, 1 - hi)


def factors(n, t):
    """Divide each one-site product by its value at the central n-fold report."""
    h = np.arange(1, n + 1) - n / 2 + 1j * t
    z = (h - 1) * (h - 1 - 1j) / (h * (h - 1j))
    w = (h - 1 - 1j) / h
    x = np.arange(-GUARD, GUARD + n)[:, None]
    j = np.arange(n)
    return z ** (x // 2 - j // 2) * w ** (x % 2 - j % 2)


def normalization(n, times):
    a = np.stack([factors(n, t) for t in times], axis=-1)
    gram = np.zeros((n + 1, 2, 2), complex)
    gram[0] = 1
    for row in a:
        gram[1:] += gram[:-1] * row[:, :, None].conj() * row[:, None, :]
    assert abs(gram[-1].sum().imag) < 1e-10
    return float(gram[-1].sum().real), float(np.trace(gram[-1]).real)


def trial(n, direction):
    times = arms(n, direction)
    norm, erased = normalization(n, times)
    z, _, u = np.array([inertia.study.phases(n, t) for t in times]).T
    stops = [0, 1, n, n + 1]
    rates = []
    for m in stops:
        p = [abs(np.sum(u**m * z**j)) ** 2 / norm for j in (-1, 0, 1)]
        rates.append(np.rint(np.array(p) * UNIT).astype(int).tolist())
    return dict(frequencies=rates, erased=round(2 * UNIT / erased))


def read(mounted=False):
    if mounted:
        raise ValueError("Use the deposited guide")
    base = guide.HERE
    raw = (base / "guide.json").read_bytes()
    chart = json.loads(raw)
    pin = sha256(
        (base / "receipts/level202-r13952/manifest.json").read_bytes()
    ).hexdigest()
    assert chart["manifest_sha256"] == pin == guide.PIN
    sites = chart["source_offsets"]
    schedule = guide.schedule(sites, chart["priorities"])
    assert schedule == chart["schedule"] and schedule["sweep_counts"] == 7
    assert schedule["first_parity"] == 0 and schedule["prefix_counts"] == 40
    rows = []
    for n in range(1, 9):
        delta = 4 * asin(sin(Q / 2) / hypot(n, 1))
        rows.append(
            dict(
                n=n,
                stops=[0, 1, n, n + 1],
                flight=2 * Q / delta,
                right=trial(n, 1),
                left=trial(n, -1),
            )
        )
    return dict(
        unit=UNIT,
        manifest_sha256=pin,
        guide_sha256=sha256(raw).hexdigest(),
        receivers=sites[ANCHOR - 2 : ANCHOR + 10],
        trials=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
