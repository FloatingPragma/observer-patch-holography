"""Signed two-branch arrival tests with a stationary or translating detector."""

from itertools import combinations
from math import asin, atan, cos, pi, sin, sqrt

import numpy as np

from ...research.free_records.box import cli
from ..calibration import inertia

N, OFFSET, WIDTH = 3, 220, 19
RATE = atan(1 / N)
K0 = asin(sqrt(3 / 5))
PHASES = np.array([1, -1, 1j, -1j])
WORDS = list(combinations(range(WIDTH), N))
HOME = WORDS.index((6, 7, 8))
AWAY = WORDS.index((8, 9, 10))


def line(k, high):
    return 2 * (RATE + (1 if high else -1) * asin(sin(RATE) * cos(k)))


def speed(k):
    return 2 * sin(k) / sqrt(N * N + sin(k) ** 2)


def launch(k, mixed):
    def branch(upper):
        t = inertia.parameter(N, k, upper)
        v = np.array([inertia.study.amplitude(w, t) for w in WORDS])
        return v / v[HOME]

    v = branch(False)
    if mixed:
        # Choose the admixture to match a fictitious positive-curvature
        # line at one delay. The subsequent comparisons are not fitted.
        hi, lo, goal = np.exp(
            -1j * np.array([line(k, True), line(k, False), 4 * RATE + k * k / 3])
        )
        v = branch(True) + (hi - goal) / (goal - lo) * v
    return v / np.linalg.norm(v)


def pair(z):
    return [float(z.real), float(z.imag)]


def trial(k, mixed=False):
    u = np.ones(len(WORDS)) / sqrt(len(WORDS))
    v = launch(k, mixed)
    raw = u[:, None] + v[:, None] * PHASES
    weights = np.sum(abs(raw) ** 2, axis=0)
    shots = raw / np.sqrt(weights)
    rows = [abs(shots[HOME]) ** 2, abs(shots[AWAY]) ** 2]
    for m in range(1, 5):
        inertia.sweep(shots, WORDS, WIDTH)
        if m in (1, 2, 4):
            rows.append(abs(shots[AWAY if m == 4 else HOME]) ** 2)
    a, b, c, d, e = (np.array(rows) * weights) @ PHASES.conj() / 4
    z, r, q, held = b / a, c / a, d / a, e / a
    assert abs(z - np.exp(2j * k)) < 1e-11
    target = 4 * RATE + k * k / 3 if mixed else line(k, False)
    assert abs(r - np.exp(-1j * target)) < 1e-11
    defect = abs(q - r * r)
    if not mixed:
        assert abs(held - z * r**4) < 1e-11 and defect < 1e-11
    return dict(
        k=k,
        mixed=mixed,
        weights=weights.tolist(),
        probabilities=np.array(rows).tolist(),
        reference=float(abs(a)),
        cell=pair(z),
        first=pair(r),
        second=pair(q),
        moving_fourth=pair(held),
        first_phase=float(-np.angle(r)),
        one_line_residual=float(defect),
        moving_per_sweep=float(-np.angle(held) / 4) if not mixed else None,
    )


def packet(v):
    k = asin(3 * v / sqrt(4 - v * v))
    t = inertia.parameter(3, k, False)
    a, b = 2.25 + t * t, 2.25 + (t - 1) ** 2
    rho = (1 - 2 / a) * (1 - 2 / b)
    return dict(velocity=v, k=k, t=t, tail_ratio=rho, close=(1 - rho**32) ** 2)


def read(mounted=False):
    chart = inertia.apparatus(mounted)
    assert len(chart["layers"]) == 7 and inertia.align(chart["priority"])[1] == 0
    runs = [trial(K0 + offset * pi / 24) for offset in (-1, 0, 1)]
    control = [trial(k, True) for k in (pi / 24, pi / 12, pi / 6)]
    assert all(-pi < 4 * (r["first_phase"] - r["k"] / 2) < 0 for r in runs)
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        window=chart["sites"][OFFSET : OFFSET + WIDTH],
        settings=["1", "-1", "i", "-i"],
        counts_and_first_sites=[[0, 226], [0, 228], [7, 226], [14, 226], [28, 228]],
        translating=runs,
        fixed_mixtures=control,
        curvature=5 * sqrt(6) / 32,
        packet=[packet(v) for v in (0.45, 0.5, 0.55)],
    )


if __name__ == "__main__":
    cli(read, __file__)
