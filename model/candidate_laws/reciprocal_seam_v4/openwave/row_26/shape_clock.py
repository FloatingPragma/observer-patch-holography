"""Compare changing the prepared entropy to waiting on an unprobed release."""

import json
from pathlib import Path

import sympy as s

from . import dual_face as d

OUT = Path(__file__).with_suffix(".json")
R = s.Rational


def chart():
    m = d.t.pair
    v, g, odd = m.panel()
    left = g.inv() * v.T
    turns = [m.step(odd[j::2]) for j in [1, 0]]
    rows = []
    for w in m.WORDS:
        x = s.eye(3)[[i - 1 for i in w], :]
        z = (x[:3, :] - x[[5, 4, 3], :]) / 2
        rows.append(list(z * z.T))
    # Each word carries the entire six-name comparison at that stop.
    moments = s.Matrix(rows).T

    def gram(x):
        prob = s.Matrix(
            [s.expand((v[i, :] * x * left[:, i])[0]) for i in range(v.rows)]
        )
        return (moments * prob).reshape(3, 3)

    def launch(p, t):
        a, w = d.ensemble(p, t, d.FACES[0])
        return s.simplify(left * a * s.diag(*w) * a.T * v)

    ref = launch(1 - 2 * d.STAR, s.S.Zero)
    # t'(1) = 9g/2, and the background weights have zero derivative.
    x = 9 * d.STAR / 2 * 100 * (launch(1 - 2 * d.STAR, R(1, 100)) - ref)
    return gram, turns, ref, x


def report():
    gram, turns, ref, x = chart()
    g = d.STAR
    n = s.ones(3, 1)
    rows = []
    for i in range(9):
        assert gram(ref) == g * s.eye(3)
        b = -gram(x) / (2 * g)
        # Strain is the derivative of the positive square root of
        # g times the dual Gram matrix at its isotropic reference.
        q = (n.T * b * n)[0] / 3
        rows.append(
            dict(
                count=i,
                volume=str(s.trace(b)),
                axial=str(q),
                face_area=str(s.trace(b) - q),
                length_tensor=[list(map(str, row)) for row in b.tolist()],
            )
        )
        turn = turns[i % 2]
        x = d.t.pair.canon(turn * x * turn.inv())
        assert turn * ref == ref * turn
    return dict(
        holders=json.loads(d.OUT.read_bytes())["chart"]["holders"],
        parameter="derivative in h at 1",
        records=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
