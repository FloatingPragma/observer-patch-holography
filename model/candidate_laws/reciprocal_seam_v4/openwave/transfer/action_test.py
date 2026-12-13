"""Bound the signed gaps and propagate the terminal detector backwards in native order."""

import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from . import action as a


def read():
    return json.loads(Path(a.__file__).with_suffix(".json").read_bytes())


def test_phase_comparison():
    saved = read()
    a.check(a.read(), saved)
    iv = MPIntervalContext()
    iv.dps = 55
    at_first = {}
    for m, run in zip((4, 5), saved["runs"], strict=True):
        assert run["sweeps"] == m and run["local_counts"] == 7 * m
        p, e = {}, {}
        for n in (1, 2, 3):
            # Direct inversions of the cell multiplier Z and sweep multiplier lambda.
            u = m + iv.sqrt(m * m - 1 - n * n)
            x = u * u - n * n - 1
            y = u * u + n * n - 1
            assert x > 0 and y > 0
            p[n] = iv.atan2(2 * n * u, x)
            e[n] = 2 * iv.atan2(2 * n, y)
            assert (
                abs(
                    2 * iv.sin(p[n]) / iv.sqrt(n * n + iv.sin(p[n]) ** 2)
                    - iv.mpf(2) / m
                )
                < 1e-45
            )
        for record in run["records"]:
            split = tuple(record["split"])

            def excess(values):
                return values[3] - sum(values[n] for n in split)

            dx, de = excess(p), excess(e)
            phase = 2 * dx - m * de
            assert phase > 0 and phase < iv.pi
            assert 0 < m * de and m * de < iv.pi
            assert abs(record["moving_phase"] - phase) < 1e-12
            assert abs(record["fixed_phase"] + m * de) < 1e-12
            assert abs(record["momentum_difference"] - dx) < 1e-12
            weighted = np.asarray(record["probabilities"]) * record["weights"]
            reported = np.array([complex(*z) for z in record["cross_terms"]])
            np.testing.assert_allclose(
                weighted @ a.PHASES.conj() / 4, reported, atol=1e-15, rtol=0
            )
            assert abs(reported).min() > 3.6e-6
            if m == 4:
                at_first[split] = phase / m
            else:
                # Integral of the momentum contrast from the interval antiderivative.
                integral = at_first[split] - phase / m
                assert integral > 0
                assert abs(record["integrated_momentum_difference"] - integral) < 1e-13
                assert abs(record["from_first_speed"] - phase / m) < 1e-12


def terminal(m):
    chart = json.loads((a.guide.HERE / "guide.json").read_bytes())
    ranks = chart["priorities"]
    layers = [[] for _ in range(7)]
    clocks = [0] * len(chart["source_offsets"])
    for j in sorted(range(len(ranks)), key=ranks.__getitem__):
        turn = max(clocks[j], clocks[j + 1])
        layers[turn].append(j)
        clocks[j] = clocks[j + 1] = turn + 1
    prefix, parity = a.branch.inertia.align(ranks)
    assert parity == 0 and len(prefix) == 40
    # Adjoint detector. Exit analyser, native sweeps, inverse launch analyser.
    steps = prefix[::-1] + layers[::-1] * m + prefix
    lo, hi = a.START + a.AWAY[0], a.START + a.AWAY[-1]
    for links in steps:
        lo -= lo - 1 in links
        hi += hi in links
    assert lo <= a.START and hi >= a.START + a.WIDTH - 1
    length = hi - lo + 1

    def rank(i, j, k):
        return i + j * (j - 1) // 2 + k * (k - 1) * (k - 2) // 6

    x, y, z = np.transpose(
        [(i, j, k) for k in range(2, length) for j in range(1, k) for i in range(j)]
    )
    np.testing.assert_array_equal(rank(x, y, z), np.arange(len(x)))
    detector = np.zeros(len(x), complex)
    detector[rank(*(np.array(a.AWAY) + a.START - lo))] = 1
    points = [
        (x, x + 1 < y, np.ones_like(x)),
        (y, y + 1 < z, y),
        (z, z + 1 < length, z * (z - 1) // 2),
    ]
    for h, links in enumerate(steps):
        mask = np.zeros(len(clocks), bool)
        mask[links] = True
        # Reverse a half exchange until reaching the adjoint of the inverse prefix.
        scale = 0.5 - 0.5j if h < len(steps) - len(prefix) else 0.5 + 0.5j
        local = mask[lo : hi + 1]
        if not local.any():
            continue
        for position, free, delta in points:
            src = np.flatnonzero(free & local[position])
            dst = src + delta[src]
            mix = scale * (detector[src] - detector[dst])
            detector[src] -= mix
            detector[dst] += mix
    incoming = rank(*(np.array(a.WORDS).T + a.START - lo))
    assert abs(np.linalg.norm(detector[incoming]) - 1) < 1e-12
    return detector[incoming].conj() @ a.prepare(m)


def test_native_schedule():
    for run in read()["runs"]:
        out = terminal(run["sweeps"])
        for j, record in enumerate(run["records"], 1):
            p = abs(out[j] + a.PHASES * out[0]) ** 2 / record["weights"]
            np.testing.assert_allclose(
                p, record["probabilities"][2], rtol=0, atol=1e-15
            )
