"""When two terminal charge means and the miss count can agree exactly."""

import json
from itertools import combinations
from pathlib import Path

import sympy as sp

HERE = Path(__file__).parent
FREE = json.loads((HERE / "class_charge.json").read_bytes())
WATCH = json.loads((HERE.parent / "row_13" / "intact.json").read_bytes())


def form(bank, scale):
    h = sp.diag(*bank[:6])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        mid = sp.Rational(bank[i] + bank[j], 2)
        h[i, j] = (bank[6 + 2 * k] - mid) + sp.I * (mid - bank[7 + 2 * k])
        h[j, i] = sp.conjugate(h[i, j])
    return h / scale


def reports(stop, watch):
    bank = (WATCH if watch else FREE)["series"][str(stop)]["banks"]
    q = form(bank["fixed"], 10**10)
    if watch:
        w = form(bank["survival"], 10**12)
        return q + sp.Rational(3, 20) * w, w
    return q, sp.eye(6)


def test_known_schedule():
    assert FREE["manifest"] == WATCH["manifest"]
    for t in range(48, 80, 4):
        for watch, threshold in (
            (False, sp.Rational(147, 1000)),
            (True, sp.Rational(1494, 10000)),
        ):
            q, w = reports(t, watch)
            centered = q - threshold * w
            for block in (-centered[:3, :3], centered[3:, 3:]):
                safe = block - sp.Rational(15, 100000) * sp.eye(3)
                for n in (1, 2, 3):
                    assert safe[:n, :n].det().expand() > 0


def test_same_miss_and_mean():
    def point(stop, watch, v):
        q, w = reports(stop, watch)
        v = sp.Matrix(v)

        def mean(h):
            return ((v.H * h * v)[0] / (v.H * v)[0]).expand()

        return sp.Matrix([1, 1 - mean(w), mean(q)])

    target = point(52, True, [4, -7 + sp.I, 6, 0, 0, 0])
    pool = sp.Matrix.hstack(
        point(76, True, [0, 0, 0, 5, 1, 0]),
        point(48, False, [0, 0, 0, 6, 6 + 5 * sp.I, sp.I]),
        point(48, False, [0, 0, 0, 1, 0, 0]),
    )
    weights = pool.inv() * target
    assert pool * weights == target
    assert min(weights) > sp.Rational(1, 1000)
    assert sum(weights) == 1
