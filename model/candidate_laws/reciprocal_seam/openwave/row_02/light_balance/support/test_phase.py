"""Cross-check the two delivery histories by independent oscillator evolution."""

from copy import deepcopy
import json
from math import asin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm
from sympy import Rational

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support import (
    phase as p,
)

REF = json.loads(p.m.OUT.read_text())
DATA = json.loads(p.OUT.read_text())


def test_receipts():
    assert p.run() == DATA
    assert [r["correction"] for r in DATA["results"]] == ["0", "7/1404", "0", "0", "0"]
    for r in DATA["results"]:
        assert r["recovered"] == pytest.approx(float(Rational(r["direct"])), abs=1e-12)
    assert 30 * asin(2 * sqrt(2) * 8e-6 / 0.99869) < 1 / 1404


def test_independent_oscillators():
    # Each history is propagated in the basis of the field before the stage.
    # Centre each oscillator on its own displaced sector during the free step.
    n = 18
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    for chart, signals, taps in zip(
        REF["charts"], DATA["results"], REF["meter"]["records"], strict=True
    ):
        edges = [(i, j) for i, j, _ in chart["links"]]
        e = np.array([float(Rational(v)) for i, j, v in chart["links"]])

        def shift(edge):
            i, j = edge
            return np.array([int(t == (i, j)) - int(t == (j, i)) for t in edges])

        face = np.array([sum(map(shift, p.m.walk(c))) for c in chart["faces"]])
        _, freq, axes = np.linalg.svd(face, full_matrices=False)
        omega = freq * np.sqrt(1 - freq**2 / 36)
        turn = np.exp(-2j * np.outer(np.arcsin(freq / 6), np.arange(n)))

        def step(opening):
            proj = axes @ opening
            static = opening - axes.T @ proj
            states = []
            for amp, rot in zip(proj / np.sqrt(36 * omega), turn, strict=True):
                disp = expm(amp * (a.T - a))
                states.append(disp.T @ (rot * disp[:, 0]))
            return np.exp(-1j * (static @ static) / 108), states

        for port, plan, tap in zip(signals["ports"], REF["plans"], taps, strict=True):
            start = e.copy()
            for s, t in zip(plan[:-1], tap["stage"], strict=True):
                start += t * shift(s)
            phase, late = step(start)
            first, early = step(start + shift(plan[-1]))
            coherent = phase.conjugate() * first
            for left, right in zip(late, early, strict=True):
                coherent *= np.vdot(left, right)
            assert abs(coherent - complex(2 * port["X"] - 1, 2 * port["Y"] - 1)) < 1e-12
            for when, opening in (("late", start), ("early", start + shift(plan[-1]))):
                actual = [float(Rational(v)) for v in port[when]]
                assert np.allclose(-face @ opening / 3, actual, atol=1e-14, rtol=0)


def test_controls():
    result = DATA["results"][1]
    faces = DATA["base_faces"] + result["additional_face"]
    rows = deepcopy(result["ports"])
    marked = [dict(r, X=0.5, Y=0.5) for r in rows]
    with pytest.raises(ValueError, match="contrast"):
        p.decode(faces, marked)
    # Rotate one reference by a known angle, leaving magnetic marks untouched.
    z = complex(2 * rows[0]["X"] - 1, 2 * rows[0]["Y"] - 1) * np.exp(1j / 100)
    rows[0].update(X=(1 + z.real) / 2, Y=(1 + z.imag) / 2)
    assert abs(p.decode(faces, rows)["recovered"] - result["recovered"] - 0.03) < 1e-11
