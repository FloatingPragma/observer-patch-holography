"""Calibrate a common frequency reader for four marked paths."""

from fractions import Fraction as F
from hashlib import sha256
import json

import sympy as sp

from .. import flashes as f


def fronts():
    src, cols, n, _, *_ = f.pilot.geometry()
    sides = f.pilot.signs(cols)
    output = {b: [[] for _ in range(4)] for b in f.LISTEN}
    for a in f.SEND:
        x = cols[a]
        for t, nxt in enumerate(f.pilot.direct(cols, n, x, 7), 1):
            assert all(len(sides[e]) == 2 for e, z in x.items() if z)
            x = nxt
            for b in f.LISTEN:
                y = [-cols[b][e] * x.get(e, 0) for e in f.sky.rim(cols[b], n[b])]
                if t < 4:
                    assert not any(y)
                else:
                    output[b][t - 4].append(y)
    return src, {b: list(map(sp.Matrix, y)) for b, y in output.items()}


def stack(rows, memory):
    return [
        sp.Matrix.hstack(
            *(rows[t - i] if i <= t else sp.zeros(4, 6) for i in range(memory + 1))
        )
        for t in range(len(rows))
    ]


def calibrate(rows, memory):
    head, tail, third = stack(rows[:3], memory)
    both = tail.col_join(third)
    # Losing one tap forces every gain to vanish for this test.
    h, t, u = stack(rows[:3], memory - 1)
    assert t.col_join(u).rank() == t.col_join(u).col_join(h).rank()
    basis = both.nullspace()
    usable = [v for v in basis if all(head * v)]
    w = max(usable, key=lambda z: min(map(abs, head * z)) / sum(map(abs, z)))
    w = w / sum(map(abs, w))
    assert both * w == sp.zeros(8, 1)
    return w, head * w


def trial(z):
    # Three real preparations. z is the initial angular increment
    # encoded as the cosine and sine of the turn.
    x, y = z
    return sp.Matrix([[1, 1, 0], [1, x, y], [1, x * x - y * y, 2 * x * y]])


def sample(panel, reader, commands):
    # Linear combinations of matched free releases at each appointment.
    return [
        sum(
            (
                (row * reader) * commands[t - i, :]
                for i, row in enumerate(panel[: t + 1])
            ),
            sp.zeros(4, 3),
        )
        for t in range(3)
    ]


def report(rows, memory):
    raw = sp.ones(6, 1)
    panel = stack(rows, memory)
    w, g = calibrate(rows, memory)
    d = panel[3] * w
    assert all(d)
    # In the unit one-norm convention, component errors of 10^-10
    # rotate every recovered quadrature by less than .008 radian.
    assert F(2, 10**20) < min(map(abs, g)) ** 2 * F(79, 10000) ** 2
    logs = []
    for pair in [(F(4, 5), F(3, 5)), (F(3, 5), F(4, 5))]:
        cmd = trial(pair)
        bad = sample(rows, raw, cmd)
        good = sample(panel, w, cmd)
        for t, row in enumerate(good):
            assert row == g * cmd[t, :]
        mix = []
        for i in range(4):
            a, b, c = bad[1][i, :]
            assert a > 0 and a * a > b * b + c * c
            mix.append(str((a * a - b * b - c * c) / (a * a)))
        logs.append(
            dict(
                command=list(map(str, pair)),
                raw_deficit=mix,
                recovered=[list(map(str, r[0, :] / g[0])) for r in good],
            )
        )
    return dict(
        memory=memory,
        coefficients=list(map(str, w)),
        gains=list(map(str, g)),
        held_fourth_leak=list(map(str, d)),
        tail_ranks=[
            [u.col_join(v).rank(), u.col_join(v).col_join(a).rank()]
            for a, u, v in (stack(rows[:3], i) for i in (memory - 1, memory))
        ],
        impulse_sha256=sha256(
            " ".join(str(x) for row in rows for x in row).encode()
        ).hexdigest(),
        trials=logs,
    )


def record():
    src, impulses = fronts()
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports=src["ports_sha256"],
        send=list(f.SEND),
        receivers={
            str(b): report(rows, m)
            for (b, rows), m in zip(impulses.items(), [2, 1], strict=True)
        },
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
