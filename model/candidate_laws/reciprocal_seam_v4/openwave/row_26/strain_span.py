"""Angular and ordered controls for a colour comparison on the occupied guide."""

import json
from pathlib import Path

import sympy as s

from . import mirror_sector as mirror

OUT = Path(__file__).with_suffix(".json")
pair = mirror.pair
canon = pair.canon
EYE = s.eye(5)


def word(w):
    def dot(i, j):
        return s.Rational(
            int(w[i] == w[j])
            - int(w[i] == w[5 - j])
            - int(w[5 - i] == w[j])
            + int(w[5 - i] == w[5 - j]),
            4,
        )

    return [
        dot(0, 0) - dot(1, 1),
        dot(0, 0) + dot(1, 1) - 2 * dot(2, 2),
        2 * dot(0, 1),
        2 * dot(0, 2),
        2 * dot(1, 2),
    ]


def sample():
    v, g, odds, products = mirror.maps()
    left = g.inv() * v.T
    table = s.Matrix([word(w) for w in pair.WORDS])
    ops = [left * s.diag(*table[:, j]) * v for j in range(5)]
    z = mirror.sectors(odds)["111"]
    links = [odds[j, j + 1] for j in range(5)]
    a, b = pair.step(links[1::2]), pair.step(links[::2])
    return v, g, table, ops, z, a, b, products[0, 1, 2]


def change(g, ops, u):
    adj = canon(g.inv() * u.H * g)
    return [canon(adj * o * u - o) for o in ops]


def covariance(ops, rho):
    return s.Matrix([[s.expand(s.trace(rho * x * y)) for y in ops] for x in ops])


def raw(g, v, table, rho, j, horizon):
    """Use the full word operators through the path, without intermediate projection."""

    def tag(x):
        return s.diag(*table[:, j]) * x

    def evolve(x):
        for t in range(horizon):
            for i in range((t + 1) % 2, 5, 2):
                x = canon((x + s.I * pair.swap(x, i, i + 1)) / (1 + s.I))
        return x

    first = evolve(tag(v))
    last = tag(evolve(v))
    diff = first - last
    x = s.expand(s.trace(g.inv() * first.H * last * rho))
    return s.expand(s.trace(g.inv() * diff.H * diff * rho)), -2 * s.im(x)


def report():
    v, g, table, ops, z, a, b, control = sample()
    rho = (EYE + 12 * z) / 17

    def measured(r):
        weights = (v * r * g.inv() * v.T).diagonal()
        return table.T * s.diag(*weights) * table

    assert all(canon(y * z - z * y) == s.zeros(5) for y in [a, b, *ops])
    moments = {}
    for name, r in [("odd", z), ("even", (EYE - z) / 4), ("balanced", rho)]:
        assert all(s.trace(r * o) == 0 for o in ops)
        moments[name] = dict(
            raw=list(map(str, measured(r).diagonal())),
            compressed=list(map(str, covariance(ops, r).diagonal())),
        )
    blocks = {}
    for name, u in [("A", a), ("B", b), ("BA", canon(b * a)), ("AB", canon(a * b))]:
        inc = change(g, ops, u)
        cov = covariance(inc, rho)
        blocks[name] = dict(
            rank=cov.rank(),
            blind=[list(map(str, d)) for d in cov.nullspace()],
            variances=list(map(str, cov.diagonal())),
        )
    x = ops[0]
    y = x + change(g, ops, a)[0]
    comm = canon(s.I * (x * y - y * x))
    return dict(
        chart=pair.six_radii.chart(),
        static=moments,
        increments=blocks,
        raw_BA_variances=[str(raw(g, v, table, rho, j, 2)[0]) for j in (0, 2)],
        pulse_A_O0=dict(
            compressed=str(s.trace(rho * comm)),
            product012=str(s.trace(control * comm)),
            raw=str(raw(g, v, table, rho, 0, 1)[1]),
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
