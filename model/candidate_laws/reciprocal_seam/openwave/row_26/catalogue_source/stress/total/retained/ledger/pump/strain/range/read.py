"""Recover a timed transfer twice, retaining the measured side input."""

import argparse
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path

from sympy import eye, Matrix, ones, zeros

from ..scale.read import hand, pump
from .. import read as strain

HERE = Path(__file__).resolve().parent
FACES = (0, 3, 1)
CONTACTS = (0, 22, 7)
H = Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])


def encode(a):
    return [list(map(str, row)) for row in a.tolist()]


def identify(y, side):
    # No stencil entries or symmetry imposed.
    return 9 * (2 * y[0] - y[1]) * (y[0] - ones(3, 1) * side[0]).inv()


def probe(C, A, launch, gain):
    # Matrix columns denote separate copies. B is the magnetic reading,
    # namely the coefficient in the electric update, on the changed control.
    u = A.inv()
    for i in FACES:
        u[i, i] *= gain
    b = zeros(C.cols, 3)
    e = launch
    y, side = [], []
    for _ in range(3):
        b -= u * (C.T * e) / 3
        y.append(-3 * b[FACES, :])
        side.append(-3 * b[2, :])
        e += C * b / 3
    z = identify(y, side)
    assert z == gain * H
    assert y[2] == 2 * y[1] - y[0] - z * (y[1] - ones(3, 1) * side[1]) / 9
    assert 9 * (2 * y[0] - y[1]) * y[0].inv() != z
    return dict(interior=[encode(v) for v in y], side=[encode(v)[0] for v in side]), z


def frequency(z, r):
    s = 9 * (r - 2 + 1 / r)
    sp = 9 * (1 / r - r)
    t = (z + s * eye(3)).inv()
    dt = -sp * t * t

    def pair(i, j):
        squared = t[i, j] * t[j, i] / (t[i, i] * t[j, j])
        delay = sum(dt[k, k] / t[k, k] for k in (i, j)) / 2 - dt[i, j] / t[i, j]
        return squared, delay

    short, delay = pair(0, 1)
    assert pair(2, 1) == (short, delay)
    assert pair(0, 2) == (short**2, 2 * delay)
    assert 0 < short < 1 and delay > 0
    return dict(s=str(s), short_squared=str(short), short_delay=str(delay))


def shortcut(s):
    t = (H + s * eye(3)).inv()
    v = s * t * ones(3, 1)

    def residual(b):
        r = t + b * v * v.T
        delta = r[0, 2] - r[0, 1] * r[1, 2] / r[1, 1]
        assert delta == b * (s / (6 + s)) ** 2 / (1 + b * v[1] ** 2 / t[1, 1])
        return delta

    lo, hi = [residual(1 / (19 * a)) for a in (s + 6, s)]
    assert 0 < lo < hi
    return [str(lo), str(hi)]


def witness():
    samples = []
    for i in range(1, 6):
        r = Q(2, 3) ** i
        s = 9 * (r - 2 + 1 / r)
        samples.append((s, 2 * i * (6 + s) ** 2 * 9 * (1 / r - r)))
    result = sum(y / prod(s - a for a, _ in samples if s != a) for s, y in samples)
    assert Q(38, 1000) < result < Q(39, 1000)
    return str(result)


def run(full=False):
    src, p, C, stock, cuts = hand.charts(full)
    _, _, A = pump.chart()
    assert [p["ids"][i] for i in FACES] == [77348, 77352, 77458]
    electrodes = {
        u for ks, _ in cuts for k in ks for u in (p["taps"][k][0], p["taps"][k][3])
    }
    a = zeros(C.rows, 3)
    launches = []
    for j, k in enumerate(CONTACTS):
        x, y = p["taps"][k][0], p["taps"][k][3]
        assert not electrodes.intersection((x, y))
        w = pump.r.swap_term(stock[x - pump.BASE], stock[y - pump.BASE]).flux
        assert abs(w) == 1
        a[k, j] = C[k, FACES[j]]
        launches.append([x - pump.BASE, y - pump.BASE, int(a[k, j] / w)])
    ports = C.T * a
    assert ports[FACES, :] == eye(3) and ports[2, :] == -ones(1, 3)
    assert sum(x * x for x in ports) == 6
    loops = C[:, FACES]
    assert C.T * loops == ports * H
    assert all(
        min(i, j) >= 0
        for i, j in zip(p["left"], p["right"], strict=True)
        if i in (*FACES, 2) or j in (*FACES, 2)
    )
    # Third wait uses the second B on measured neighbours. No missing
    # column touches the first electric update or the three receiver faces.
    rows = {}
    for gain in (Q(1), Q(15, 16), Q(17, 16)):
        raw, z = probe(C, A, a, gain)
        circles, other = probe(C, A, loops, gain)
        assert z == other
        # Predict the pressure ticket from the probes alone. Turning the
        # middle face too leaves this odd ticket exactly unchanged.
        odd = Matrix([1, 0, -1])
        eigen = odd.dot(z * odd) / 2
        assert z * odd == eigen * odd
        predicted = 2 - eigen / 9
        actual = strain.score(p, C, A, C[:, 0] - C[:, 1], "uniform_magnetic", gain - 1)[
            1
        ]
        assert predicted == actual
        rows[str(gain)] = dict(
            held_pressure_ratio=str(predicted),
            exchange=raw,
            circulation=circles,
            recovered=encode(z),
            bands=[frequency(z, Q(2, 3) ** i) for i in range(1, 6)],
        )
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        launch_signs=launches,
        controls=rows,
        free_residual=[shortcut(Q(k["s"])) for k in rows["1"]["bands"]],
        fourth_difference_over_log=witness(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    record = run(args.full)
    if args.verify:
        assert record == json.loads((HERE / "readings.json").read_bytes())
        print("Verified both timed transfers and the side-channel bounds.")
    else:
        print(json.dumps(record, indent=2))
