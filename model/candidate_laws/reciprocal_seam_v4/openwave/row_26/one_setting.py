"""Transported colour at one angle. Only the final sign enters each contrast."""

import json
from math import cos, pi, sqrt
from pathlib import Path

import numpy as np

from ... import charts
from . import charge_profile as cp

OUT = Path(__file__).with_suffix(".json")
SHOTS = 2**47
SEED = 1235345
ERROR = 4.01e-7
ARMS = ("native", "reversed", "planar")
STEPS = (1, 6)
SQUARES = dict(native=2 + 2 / sqrt(5), reversed=2 - 2 / sqrt(5), planar=3.0)


def average(c):
    return (32 * c * c + 16 * c - 3) / 45


def ratio(k, s):
    """Raw changes at reference 3 divided by those at 4."""
    c = cos(k * pi / 6)
    arm = average(c)
    tip = average(2 * (1 - s * (1 - c) / 4) ** 2 - 1)
    return (arm - tip) / (1 - arm)


def solve(r):
    """Unique s on [0,4] at the native pi/6 setting, allowing endpoint clipping."""
    lo, hi = 0.0, 4.0
    for _ in range(54):
        mid = (lo + hi) / 2
        if ratio(1, mid) < r:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def pair(p, k):
    # The antipode has opposite exposure. At pi the sign does not matter.
    q = charts._opposites()[p]
    return np.linalg.matrix_power(charts.pulse(q, -pi / 6) @ charts.pulse(p, pi / 6), k)


def settings(k, arm, sheet):
    """Full path matrices, using the port at the odd-numbered end of every link."""
    _, edges = sheet
    half = np.stack([pair(q, 6) for q in charts.PORTS])
    turns = np.stack([pair(p, k) for p in charts.PORTS])
    if arm == "planar":
        # Synthetic alternative. Project the three generators to their own plane.
        from scipy.linalg import expm

        h = charts.booked_generators()[:, :3, :3]
        j = (h - h.conj())[[1, 3, 10]]
        axes = j - j.mean(axis=0)
        for p, a in zip((1, 3, 10), axes, strict=True):
            turns[p, :3, :3] = expm(
                1j * k * pi / 6 * a / sqrt(np.trace(a @ a).real / 2)
            )

    mats = [np.broadcast_to(np.eye(3), (12, 3, 3))]
    for i, j in ((1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (3, 0)):
        odd = i % 2
        p = edges[i, j][-1] if odd else edges[j, i][-1]
        if arm == "reversed" and (i, j) == (4, 5):
            p = charts._opposites()[p]
        a = turns[p]
        word = a @ half @ a.conj().T @ half.conj().swapaxes(1, 2)
        np.testing.assert_allclose(
            word[:, 3:, 3:], np.broadcast_to(np.eye(2), (12, 2, 2)), atol=1e-12, rtol=0
        )
        g = word[:, :3, :3]
        mats.append((g if odd else g.conj().swapaxes(1, 2)) @ mats[i - 1])
    return np.stack(mats)


def responses(k, arm, sheet):
    v = settings(k, arm, sheet)
    return np.array(
        [
            (v @ v[i].conj().swapaxes(1, 2)).trace(axis1=-2, axis2=-1).real.mean(axis=1)
            / 3
            for i in (2, 3)
        ]
    )


def interval(hits):
    means = 2 * np.array(hits, dtype=float) / SHOTS - 1
    dx, dy = means[0] - means[1]
    assert dy > 2 * ERROR
    return sorted(
        (dx + i * 2 * ERROR) / (dy + j * 2 * ERROR) for i in [-1, 1] for j in [-1, 1]
    )[::3]


def report():
    data = json.loads(cp.OUT.read_text())
    sheet = cp.guide.registration()["1235"]
    delta = np.array(data["arms"]["U"]["seven"])
    last = list(cp.stops(sheet))[-1]
    blank = last.trace(axis1=-1, axis2=-2).real / 20
    laws = blank + np.outer([0.5, -0.5], delta)
    rng = np.random.default_rng(SEED)
    panels = {}
    for k in STEPS:
        panels[str(k)] = {}
        for arm in ARMS:
            means = laws @ responses(k, arm, sheet).T
            shift = means[0] - means[1]
            theory = ratio(k, SQUARES[arm])
            assert abs(shift[0] - theory * shift[1]) < 1e-12
            hits = rng.binomial(SHOTS, np.round((1 + means) / 2, 13)).tolist()
            observed = interval(hits)
            panels[str(k)][arm] = dict(
                signed_means=means.tolist(),
                positive_counts=hits,
                shift=shift.tolist(),
                ratio=theory,
                ratio_interval=observed,
                square_interval=list(map(solve, observed)) if k == 1 else None,
            )
    return dict(
        manifest=data["manifest"],
        names=data["names"],
        seed=SEED,
        shots=SHOTS,
        mean_error=ERROR,
        transfer_to_4=delta[3],
        panels=panels,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
