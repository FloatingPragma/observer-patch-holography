"""Replay and independent controls for the common receiver."""

from fractions import Fraction as Q
from pathlib import Path
import json

import numpy as np
from scipy.special import ndtr
from . import read as r
from ..total.retained import read as held


def test_replay():
    result = r.run()
    assert result == json.loads(Path(__file__).with_name("readings.json").read_text())
    assert result["stationary"]["work"] == "25/1224"
    assert result["comparison"]["work"] == "5/1224"


def test_local_finite_words_and_pilot():
    units = 68 * 2**46

    def label(values):
        return sum(171 * units * x // 1 for x in values) // units % (171 * 256)

    _, edges = r.setup()
    rows, _ = r.field(edges)
    # Independent local sub-bin offsets. Only their total voltage should matter.
    noise = [Q((-5) ** j, 43) for j in range(6)]
    seen = {}
    for row in rows.values():
        idle = [v + w for v, w in zip(row, noise, strict=False)]
        code = label(idle)
        assert code == seen.setdefault(row[-1], code)
        for j in (-21888, -1, 1, 21887):
            sent = [
                x + Q(j * d, 171)
                for x, d in zip(idle, (0, 1, 1, 1, -1, -1), strict=True)
            ]
            assert (label(sent) - code - j) % (171 * 256) == 0
    assert len(set(seen.values())) == 157


def test_full_histograms_one_wait():
    patch, edges = r.setup()
    rows, _ = r.field(edges)
    source = [
        sum(rows[tuple(sorted(i - r.base for i in c))][:6]) for c in r.material.MATCHED
    ]
    # Directly form all cyclic bins, using the observed sparse tour distribution.
    pulse0 = [3 * int(k == 6) for k, _ in enumerate(patch["taps"])]

    def total(w):
        step = r.p.send.step(patch, w)
        return sum(step[j] for j in r.OUT)

    service = [(0, Q(1, 2)), (total(pulse0), Q(1, 2))]
    park = [(0, Q(344, 408))]
    for face, n in held.FACE.items():
        j = patch["ids"].index(face)
        w = [
            3 * ((lft == j) - (right == j)) * (1 if n > 0 else -1)
            for lft, right in zip(patch["left"], patch["right"], strict=True)
        ]
        park.append((total(w), Q(abs(n), 408)))
    assert sum(a * b for a, b in service) - sum(a * b for a, b in park) == Q(-43, 34)
    for s in (71, 72):
        x = np.arange(-128 * 171, 128 * 171 + 1) / 171

        def bins(mu):
            z = (x - float(mu)) / np.sqrt(s)
            return np.where(z[1:] < 0, np.diff(ndtr(z)), -np.diff(ndtr(-z)))

        for ref, gain in [(park, Q(1032, 17)), ([(0, 1)], Q(48))]:
            h = bins(0) * 1023 / 1024
            u = np.zeros_like(h)
            for i, z in enumerate(source):
                for sign, branch in [(1, service), (-1, ref)]:
                    a = sum(bins(z + v) * float(p) for v, p in branch)
                    h += a / (6 * 1024)
                    u += (i - 1) * sign * a
            assert abs(h.sum() - 1) < 1e-13 and abs(u.sum()) < 1e-13
            slope = -u @ np.log(h)
            assert abs(slope * s / float(gain * Q(25, 1224)) - 1) < 1e-3
            # With all cyclic translations available the optimum output is uniform.
            flat = np.fft.ifft(np.fft.fft(h) * np.fft.fft(np.ones_like(h) / len(h)))
            assert np.max(abs(flat - 1 / len(h))) < 1e-16


def test_joint_moment_recurrence():
    patch, _ = r.setup()
    _, first, second = r.moments(patch)
    columns = []
    for j in (4, 10, 23):
        tap = [int(i == j) for i in range(len(patch["left"]))]
        cols = [
            9 * (v - u) for v, u in zip(tap, r.p.send.step(patch, tap), strict=True)
        ]
        columns.append(cols)
    K = r.Matrix(columns)
    assert K[:, [4, 10, 23]] == first and K * K.T == second
