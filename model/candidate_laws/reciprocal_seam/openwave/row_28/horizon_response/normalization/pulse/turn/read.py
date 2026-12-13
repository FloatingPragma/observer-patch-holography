"""Which partner sign returns when the home comparison is balanced again?"""

from hashlib import sha256
import json
from math import acos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .. import read as pulse

HERE = Path(__file__).resolve().parent
ball = pulse.ball
UNIT = ball.IDENTITY
X, Y, Z = ball.PAULI
HOME = UNIT / sqrt(2)
VALS = (-2, -1, 1, 2, 3)


def near(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-13)


def weight(g):
    return float(np.vdot(g, g).real)


def follow(g, frame, h):
    """Match and undo a basis choice. All failures enter the accounting."""
    start = ball.marginal(g)
    losses = []
    near(frame @ frame.conj().T, UNIT)
    g = g @ frame
    for angle in (h, 2 * pi - h):
        g, loss = pulse.step.rec.visit(g, angle)
        losses.append(ball.marginal(loss))
    g = g @ frame.conj().T
    end = ball.marginal(g)
    near(start - end, sum(losses))
    near(np.linalg.det(sum(losses)), 0)
    return g


def leg(g, target):
    """Find the paired exposures from current joint table and next home signs."""
    inv = np.linalg.inv(g)
    rel = inv @ target @ inv.conj().T
    vals, axes = np.linalg.eigh(rel)
    assert 0 < vals[0] < vals[1]
    h = 2 * acos((vals[0] / vals[1]) ** 0.25)
    end = follow(g, axes[:, ::-1], h)
    near(ball.marginal(end), target / vals[1])
    matched = inv @ end
    near(matched, matched.conj().T)
    assert np.linalg.eigvalsh(matched)[0] > 0
    return end


def joint(g):
    """Partner uses the transposed reference triad aligned at the opening."""
    vec = g.reshape(4)
    out = []
    for a in ball.PAULI:
        row = []
        for b in ball.PAULI:
            p = np.array(
                [
                    [
                        np.vdot(vec, np.kron(UNIT + i * a, UNIT + j * b.T) @ vec).real
                        / (4 * weight(g))
                        for j in (1, -1)
                    ]
                    for i in (1, -1)
                ]
            )
            assert p.min() > -1e-14
            near(p.sum(axis=0), [0.5, 0.5])
            near(p.sum(axis=1), [0.5, 0.5])
            row.append(p[0, 0] + p[1, 1] - p[0, 1] - p[1, 0])
        out.append(row)
    return np.array(out)


def triangle(n, h):
    start = pulse.step.rec.START
    align = sqrt(2) * start.conj().T
    near(align @ align.conj().T, UNIT)
    g = start @ align
    near(g, HOME)
    axes = np.linalg.eigh(np.sign(n) * X)[1][:, ::-1]
    for _ in range(abs(n)):
        g = follow(g, axes, h)
    radial = ball.marginal(g) / weight(g)
    transverse = (UNIT + 3 * Y / 5) / 2
    k = leg(g, transverse)
    end = leg(k, UNIT / 2)
    r = leg(HOME, transverse)
    s = leg(r, radial)
    rev = leg(s, UNIT / 2)
    near(weight(rev), weight(end))
    near(ball.marginal(end) / weight(end), UNIT / 2)
    table = joint(end)
    near(joint(rev), table.T)
    back = leg(g, UNIT / 2)
    near(joint(back), np.eye(3))
    twist = end @ X
    near(ball.marginal(twist), ball.marginal(end))
    near(joint(twist)[2, 2], -1)
    # Predict the joint readings after both circuits have run.
    loss = sin(h / 2) ** 2
    a = loss / (2 - loss)
    b = a
    for _ in range(1, abs(n)):
        b = (a + b) / (1 + a * b)
    b *= np.sign(n)
    x = 2 * b / (1 + b * b)
    near(radial, (UNIT + x * X) / 2)
    t = -b / 3
    c = (1 - t * t) / (1 + t * t)
    u = 2 * t / (1 + t * t)
    near(table, [[c, -u, 0], [u, c, 0], [0, 0, 1]])
    near(table[1, 0] / (1 + table[0, 0]), t)
    f = pulse.frequency
    return dict(
        index=n,
        x=f(x),
        kept_per_start=f(weight(end)),
        partner_x_at_home_x=f(table[0, 0]),
        partner_x_at_home_y=f(table[1, 0]),
        reversed_y=f(joint(rev)[1, 0]),
        half_angle_tangent=f(t),
        rms_copies_at_unit_signal=f((1 - u * u) / (u * u)),
    )


def read():
    src = pulse.HERE / "record.json"
    data = json.loads(src.read_bytes())
    assert data == pulse.read()
    rows = [dict(edge=v["edge"], owner=v["owner"], h=v["h"]) for v in data["stations"]]
    rows.append(dict(edge="half exchange", h=pi / 2))
    for row in rows:
        row["comparisons"] = [triangle(n, row["h"]) for n in VALS]
    return {
        k: data[k]
        for k in ("release", "manifests", "sites", "ports", "absolute_phase_error")
    } | dict(input_sha256=sha256(src.read_bytes()).hexdigest(), runs=rows)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
