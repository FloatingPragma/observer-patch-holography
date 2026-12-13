import json
import numpy as np
from scipy.linalg import expm

from ..pivot_gate.circuit import Word, transfer
from ..pivot.winding import oriented
from .study import OUT, INITIAL, READS, RADIUS, G, report, evolve, read, tail


def test_replay():
    out = report()
    saved = json.loads(OUT.read_text())
    for t, line in enumerate(out["readings"]):
        for k, v in line.items():
            assert abs(saved["readings"][t][k] - v) < 2e-10
        assert 0 <= line["work"] <= 6 * INITIAL
        assert abs(line["exchange"] + line["electric"] - INITIAL) < 2e-10
        assert abs(line["odd"] + line["control_odd"] - 1) < 2e-10
    assert tail(RADIUS, max(READS)) < 1e-58


def test_rerun_larger_cut():
    j, field, v = evolve(416)
    for i, row in enumerate(json.loads(OUT.read_text())["readings"]):
        for k, x in read(j, field, v[i], -1).items():
            assert abs(x - row[k]) < 2e-10


def test_six_actual_centres():
    """Check an independent small compression by building all six whole permutations."""
    radius = 8
    basis = [oriented(j, s) for j in range(-radius, radius + 1) for s in range(2)]
    ids = {w: i for i, w in enumerate(basis)}
    assert len(basis) == len(ids)
    h = np.diag([sum(x * x for x in f) / 108 for _, _, f in basis])
    for m in range(6):
        left, right = (m - 1) % 6, (m + 1) % 6
        for column, (u, c, f) in enumerate(basis):

            def label(x):
                return 4 if x == u else 5 if x == c else 0

            z = transfer(Word(label(left), label(m), label(right), f[left], f[m]))
            seats = {z.left: left, z.middle: m, z.right: right}
            field = list(f)
            field[left], field[m] = z.f, z.g
            target = seats.get(4, u), seats.get(5, c), tuple(field)
            h[column, column] += G
            if target in ids:
                h[ids[target], column] -= G
    np.testing.assert_allclose(h, h.T)
    times = [0, 1, 4]
    j, _, states = evolve(radius, times)
    for sign in (-1, 1):
        launch = np.zeros(len(basis))
        launch[2 * radius : 2 * radius + 2] = [sign, 1] / np.sqrt(2)
        for t, v in zip(times, states):
            direct = (expm(-1j * t * h) @ launch).reshape(-1, 2)
            x = v * [sign, 1]
            x[j % 2 == 1] = x[j % 2 == 1, ::-1]
            np.testing.assert_allclose(x, direct, rtol=0, atol=1e-12)
