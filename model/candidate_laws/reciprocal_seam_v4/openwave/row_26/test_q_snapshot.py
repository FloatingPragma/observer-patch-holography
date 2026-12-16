"""Independent free-field comparison and exact held detector controls."""

import json
from collections import defaultdict
from fractions import Fraction as F

import sympy as sy

from . import q_exterior as ext
from . import q_snapshot as snap


def propagate(g, kicks, load, drives, n=11):
    e = defaultdict(F)
    for d, amount in load.items():
        ext.q.fb.add(e, d, F(amount))
    z = [F()] * len(g.area)
    for t in range(n):
        if t < len(drives):
            # An outgoing positive phase lowers the sending momentum.
            for d, value in zip(kicks, drives[t], strict=True):
                i, j = g.index[d], g.index[d[::-1]]
                z[i] -= 6 * value / g.area[i]
                z[j] += 6 * value / g.area[j]
        e, z = ext.q.fb.step(g, (e, z))
    return e


def test_against_native_propagation():
    g, kicks, panels = ext.apparatus()
    _, h, panel, idx = ext.q.apparatus()
    starts = [ext.q.sharp(h, panel, i, False) for i in idx]
    assert snap.AB == (h["A"], h["B"]) and snap.CD == (h["C"], h["D"])
    design = snap.design(g, kicks, panels[0] + panels[1])
    book = json.loads(snap.OUT.read_text())
    assert book["manifest"] == snap.s.MANIFEST
    for k, (word, x, y) in enumerate(
        zip(ext.q.NAMES, (0, 1, -1, 0), (1, 0, 0, -1), strict=True)
    ):
        load = {d: starts[k][d] - starts[0][d] for d in panel.edges}
        assert not load[panel.edges[0]]
        charges = [int("B" in word), int("C" in word)]
        # Unreported disturbances depend jointly on the word and the source.
        pulses = [
            [F((k + 3) * (j + 2) ** (t + 1) % 19 - 9, 7) for j in range(9)]
            for t in range(3)
        ]
        answer = propagate(g, kicks, load, pulses)
        phases = [v for block in pulses for v in block]
        assert design * sy.Matrix(phases + charges) == sy.Matrix(
            [answer[d] for d in panels[0] + panels[1]]
        )
        for arm, rec in enumerate(book["panels"]):
            a, b = rec["score_X_Y"]
            assert (a, b) == (3, (-1) ** arm)
            w = {(i, j): F(c) for i, j, c in rec["readers"]}
            assert len(w) == 29 and set(w) <= set(panels[arm])
            correct = a * x + b * y
            assert correct == rec["AD_AC_BD_BC"][k]
            assert b + sum(c * answer[d] for d, c in w.items()) == correct
            # Adversarial errors on both reported means attain this bound.
            error = sum(abs(c) for c in w.values()) / 50000
            assert error < F(14, 1000)
            for sign in (-1, 1):
                perturbed = b + sum(
                    c * (answer[d] + F(sign if c > 0 else -sign, 50000))
                    for d, c in w.items()
                )
                assert perturbed == correct + sign * error
                assert min((1, -1, 3, -3), key=lambda z: abs(perturbed - z)) == correct


def test_optimality_and_broken_detector():
    book = snap.report()
    assert json.loads(json.dumps(book)) == json.loads(snap.OUT.read_bytes())
    g, kicks, panels = ext.apparatus()
    for i, rec in enumerate(book["panels"]):
        assert rec["ceil_gain_micro"] == (84666717, 695914287)[i]
        d = snap.design(g, kicks, panels[i])
        weight = {(a, b): sy.Rational(c) for a, b, c in rec["readers"]}
        w = sy.Matrix([weight.get(t, 0) for t in panels[i]])
        assert w.T * d[:, :27] == sy.zeros(1, 27)
        # Delete one selected link. A single early disturbance can now
        # move the reading all the way to the next letter.
        row = next(k for k in range(36) if w[k] and any(d[k, :27]))
        w[row] = 0
        leak = w.T * d[:, :27]
        j = next(j for j in range(27) if leak[j])
        assert (w.T * d[:, j] * (2 / leak[j]))[0] == 2
