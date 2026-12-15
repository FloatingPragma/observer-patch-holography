"""A labelled dual face comparison and its five-stop extension."""

import json
from pathlib import Path

import sympy as s

from . import held_pressure as h

OUT = Path(__file__).with_suffix(".json")
R = s.Rational
E = s.eye(5)
FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 4))
ONE = s.Matrix([[59, 44, -58, -21]]) / 8
FIVE = (
    s.Matrix(
        [
            [320, -288, -80, -172],
            [1013, 1062, -1032, -530],
            [95, 257, -694, -198],
            [1532, 1249, -1194, -240],
            [580, 360, -480, -120],
        ]
    )
    / 480
)
TILTS = ((1, 1, -1, -1), (1, -1, 1, -1))


def operators():
    v, g, p = h.m.panel()
    left = g.inv() * v.T

    def adj(u):
        return h.m.canon(g.inv() * u.H * g)

    a, b = h.m.step(p[1::2]), h.m.step(p[::2])
    f = h.m.canon(b * a)
    q = 2 * (p[0] + p[4])
    for j in range(1, 5):
        k = j if j % 2 else j - 1
        turn = h.m.step([p[k]])
        q += p[k] + 2 * adj(turn) * p[2 * j - 1 - k] * turn
    q = h.m.canon(q)
    assert h.m.canon(adj(f) * q * f) == q
    projectors = []
    for sites in FACES:
        vec = left * h.m.initial(sites)
        projectors.append(vec * vec.T * g / 36)
    return v, g, f, q, projectors


def sweep(v, g, f, d):
    modes = [E]
    for u in (f, h.m.canon(f * f)):
        adj = h.m.canon(g.inv() * u.H * g)
        modes.extend([h.m.canon((u + adj) / 2), h.m.canon((u - adj) / (2 * s.I))])

    def table(rows):
        return s.Matrix([[s.expand(s.trace(op * y)) for y in modes] for op in rows])

    old = table([E, *h.m.panel()[2][:3], d[0]])
    face = table([E, *d])
    z = g.inv() * v.T * (h.m.initial((0, 1, 4)) - h.m.initial((0, 2, 3)))
    ref = (E + z * z.T * g / 4) / 17

    def mix(row):
        weights = face.inv() * s.Matrix([0, *row])
        return h.m.canon(
            sum((a * r for a, r in zip(weights, modes, strict=True)), s.zeros(5))
        )

    return face * old.inv(), ref, [mix(k) for k in TILTS]


def stops(g, f, q, d):
    def column(op):
        m = h.m.canon(g * op)
        return s.Matrix(
            [s.re(m[i, j]) for i in range(5) for j in range(i, 5)]
            + [s.im(m[i, j]) for i in range(5) for j in range(i + 1, 5)]
        )

    history = []
    ranks = []
    rows = column(E)
    adj = h.m.canon(g.inv() * f.H * g)
    for _ in range(5):
        history.append(d)
        rows = rows.row_join(s.Matrix.hstack(*(column(op) for op in d)))
        ranks.append([rows.rank(), rows.row_join(column(q)).rank()])
        d = [h.m.canon(adj * op * f) for op in d]
    recovered = 9 * E + sum(
        (w * op for w, op in zip(FIVE, sum(history, []), strict=True)), s.zeros(5)
    )
    assert h.m.canon(recovered) == q
    return history, ranks


def rate(op, r):
    return s.expand(s.trace(op * r))


def report():
    v, g, f, q, d = operators()
    change, ref, sources = sweep(v, g, f, d)
    history, ranks = stops(g, f, q, d)
    tilts = []
    for y in sources:
        tilts.append(
            dict(
                d_slopes=[str(rate(op, y)) for op in d],
                score_slope=str(rate(q, y)),
                norm_squared=str(rate(y, y)),
            )
        )
    p = h.m.panel()[2][2]
    controls = []
    for sign in (-1, 1):
        turn = 8 * E + sign * s.I * (E - 2 * p)
        adj = g.inv() * turn.H * g
        arm = h.m.canon(ref + (turn * d[0] * adj / 65 - d[0]) / 34)
        rows = [[rate(op, arm) for op in step] for step in history]
        controls.append(
            dict(
                sign=sign,
                rates=[list(map(str, row)) for row in rows],
                single=str(9 + ONE.dot(s.Matrix(rows[0]))),
                five=str(9 + FIVE.reshape(1, 20).dot(s.Matrix(rows).reshape(20, 1))),
                direct=str(rate(q, arm)),
            )
        )
    return dict(
        chart=h.m.six_radii.chart(),
        faces=["".join(map(str, f)) for f in FACES],
        face_change=[list(map(str, row)) for row in change.tolist()],
        face_change_det=str(change.det()),
        tilts=tilts,
        stop_ranks=ranks,
        weights_480=[list(map(int, row)) for row in (480 * FIVE).tolist()],
        controls=controls,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
