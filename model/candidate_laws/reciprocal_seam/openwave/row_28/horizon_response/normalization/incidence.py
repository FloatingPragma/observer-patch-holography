"""An optical incidence test with one independently probed interior mark."""

from hashlib import sha256
import json
from math import acos, pi, sqrt

import numpy as np
import sympy as sp

from . import read as panel

rec = panel.sky.reports
ball = rec.ball
HERE = panel.HERE
Q = sp.Rational
MARKS = {
    "O": (0, 0),
    "A": (-1, 0),
    "B": (Q(1, 3), 0),
    "D": (1, 0),
    "P": (0, Q(1, 2)),
    "Q": (0, Q(1, 4)),
    "S": (-Q(1, 5), Q(2, 5)),
    "T": (Q(1, 7), Q(2, 7)),
}
LINES = ("BOA", "OBD", "OQP", "PSA", "BQS", "TQA", "BTP", "STD")


def maximum(i, j):
    """Largest retained fraction compatible with the next normalized sign table."""
    x, y = [sp.Matrix(MARKS[k]) for k in (i, j)]
    q = 1 - x.dot(y)
    a, b = 1 - x.dot(x), 1 - y.dot(y)
    assert a > 0 and b >= 0
    p = sp.radsimp(a / (q + sp.sqrt(q * q - a * b)))
    assert 0 < p < 1
    delta = x - p * y
    assert sp.simplify((1 - p) ** 2 - delta.dot(delta)) == 0
    return p


def table(label):
    x, y = map(float, MARKS[label])
    return (ball.IDENTITY + x * ball.X + y * ball.Y) / 2


def step(g, i, j):
    """One sharp partner report. Its other outcome is retained for the two-copy test."""
    home = ball.marginal(g)
    weight = home.trace().real
    np.testing.assert_allclose(home / weight, table(i), rtol=0, atol=1e-12)
    p = maximum(i, j)
    target = table(j) * float(p) * weight
    inverse = np.linalg.inv(g)
    values, axes = np.linalg.eigh(inverse @ target @ inverse.conj().T)
    assert abs(values[1] - 1) < 1e-12 and -1e-12 <= values[0] < 1
    if values[0] < 1e-12:
        assert sp.Matrix(MARKS[j]).dot(sp.Matrix(MARKS[j])) == 1
        angle = pi
    else:
        angle = 2 * acos(sqrt(values[0]))
    out, lost = rec.visit(g, angle, axes[:, ::-1])
    np.testing.assert_allclose(ball.marginal(out), target, rtol=0, atol=1e-12)
    return out, lost, p, rec.rnd(angle / pi)


def triple(labels):
    i, j, k = labels
    if i == "O":
        g = rec.START
        scale = sp.Integer(1)
    else:
        g, _, scale, _ = step(rec.START, "O", i)
    first, loss1, p, h = step(g, i, j)
    last, loss2, q, t = step(first, j, k)
    trial = rec.interval(g, last, [loss1, loss2])
    assert abs(trial["end"]["u"] - float(scale * p * q)) < 1e-9
    click = (
        sum(
            np.linalg.norm(rec.ODD @ np.kron(a, b)) ** 2
            for a in (loss1, loss2)
            for b in (loss1, loss2)
        )
        / float(scale) ** 2
    )
    return dict(
        initial_fraction=str(scale),
        sequential_fractions=[str(p), str(q)],
        exposures_over_pi=[h, t],
        final_fraction=rec.rnd(float(p * q)),
        odd_per_starting_pair=rec.rnd(click),
    )


def mark():
    # No target matrix in this clock comparison. Visit at pi/2 and reverse
    # the surviving sign with a second pi/2 visit.
    g, first = rec.visit(
        rec.START, pi / 2, ball.frame(rec.START, ball.analyser(pi / 2, 0), ball.X)
    )
    p = np.linalg.norm(g) ** 2
    assert abs(p - 0.75) < 1e-12
    np.testing.assert_allclose(ball.marginal(g) / p, table("B"), rtol=0, atol=1e-12)
    ratio = ball.calibrated(g / sqrt(p), rec.REF)
    back, second = rec.visit(
        g, pi / 2, ball.frame(g / sqrt(p), ball.analyser(pi / 2, 0), -ball.X)
    )
    rev = np.linalg.norm(back) ** 2 / p
    assert abs(rev - 2 / 3) < 1e-12 and abs(ratio**2 - rev / p) < 1e-12
    np.testing.assert_allclose(ball.marginal(back), table("O") / 2, rtol=0, atol=1e-12)
    control = rec.interval(rec.START, back, [first, second])
    assert control["both_lost_and_odd"] == 1 / 16
    return dict(
        forward=rec.rnd(p),
        reverse=rec.rnd(rev),
        hand_ratio=rec.rnd(ratio),
        squared_hand=rec.rnd(ratio**2),
        probability_ratio=rec.rnd(rev / p),
        turn_control=control["both_lost_and_odd"],
    )


def read():
    parent = HERE / "record.json"
    old = json.loads(parent.read_bytes())
    src = ball.path(None)
    assert all(old[k] == src[k] for k in ("manifests", "sites", "ports", "release"))
    lines = {name: triple(name) for name in LINES}
    for name, row in lines.items():
        i, j, k = name
        assert sp.simplify(maximum(i, j) * maximum(j, k) - maximum(i, k)) == 0
        assert row["odd_per_starting_pair"] == 0
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        sites=src["sites"],
        parent_sha256=sha256(parent.read_bytes()).hexdigest(),
        coordinates={k: list(map(str, v)) for k, v in MARKS.items()},
        lines=lines,
        comparison=mark(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
