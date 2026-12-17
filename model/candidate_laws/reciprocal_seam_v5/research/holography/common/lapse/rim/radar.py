"""Occupied rim return protocol at both 1113-centred balls on the joint v5 chart."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import log, pi, sqrt
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

from ...calibration.single import panel
from ...consensus import response
from ...contraction import survey as s
from ...join import placement as z

HERE = Path(__file__).resolve().parent
COMMON = HERE.parents[1]
SINGLE = "492c4b6747142a7dd8f48a4594a5304adb57edaa27a7397f3718ec20b4259e99"
JOIN = "aab521670b633c0851993095345e3dff55095e0c43461ceff577d13b4730a5be"
SURVEY = "6416e97518032147a58723c83eb374bc9b8f1b2c4566eb6035fdf81c2e32fb48"
SLOPES = "387cfb06c53804b3d4b347482d425e9d9186aeeb562bd01985dc3c2daed76bf5"
BASE = 1597150000
CENTRE = 1113
ROOTS = (790, 1118)
CELL = (347, 346, 341, 340)
SCALE = 10**12


def table(info, f, j=-4):
    reg, home = info[:2]
    c, route, steps, idle = response.topology(reg, home)
    v = [0] * 15
    for x, y, k, a in route:
        v[y] = v[x] + j * (j + 2 * a * f[k])
    return c, [
        (
            [(x, y, *response.gate(v[x], v[y])) for x, y in pairs],
            [(i, response.phase(v[i])) for i in wait],
        )
        for pairs, wait in zip(steps, idle, strict=True)
    ]


def run(v, layers):
    v = v[:]
    for pairs, waiting in layers:
        for i, g in waiting:
            v[i] *= g
        for x, y, a, b, c in pairs:
            v[x], v[y] = a * v[x] + c * v[y], c * v[x] + b * v[y]
    return v


def pulse(info, f, rim, stops=3):
    c, layers = table(info, f)
    b = info[0]["sites"].index(rim)
    assert (c, b) in [(x, y) for x, y, *_ in layers[0][0]]
    assert len(layers) == 5

    def seed(i):
        return [acb(int(h == i)) for h in range(15)]

    preparation = abs(run(seed(c), layers)[b]) ** 2
    # First contact of the following list. Compare dephasing the centre then,
    # or after one or more further returns to the same link.
    turn = layers[1:] + layers[:1]
    v = run(seed(b), layers[:1])
    w = run(seed(c), turn)[b]
    readings = []
    for _ in range(stops):
        right = w * v[c]
        v = run(v, turn)
        left = v[b] - right
        off = abs(v[b]) ** 2
        on = abs(left) ** 2 + abs(right) ** 2
        readings.append((off, on, on - off))
    return preparation, readings


def encode(ball):
    k = round(float(ball) * SCALE)
    assert abs(ball * SCALE - k) < 1
    return k


def evaluate(info, fields, pairs, rim):
    with ctx.workprec(response.PREC):
        curves = {k: pulse(info, fields[k], rim) for k in range(len(fields))}
        m = min(encode(a) for a, _ in curves.values())
        e = min(encode(abs(d)) for _, v in curves.values() for _, _, d in v)
        slopes = []
        for t in range(3):
            delta = [curves[y][1][t][2] - curves[x][1][t][2] for x, y in pairs]
            slopes.append(
                [
                    sum(int(w > 0) for w in delta),
                    sum(int(w < 0) for w in delta),
                    min(map(encode, delta)),
                    max(map(encode, delta)),
                ]
            )
        assert m > 120_000_000_001 and e > 200_000_001
        bounds = []
        for level in [0, -3]:
            selected = [
                encode(a[1][2][2]) for i, a in curves.items() if fields[i][11] == level
            ]
            bounds.append([min(selected) - 1, max(selected) + 1])
        assert bounds[0][0] > bounds[1][1]
        gap = min(
            encode(abs(curves[340][1][2][2] - a[1][2][2]))
            for i, a in curves.items()
            if i != 340
        )

        def save(k):
            a, y = curves[k]
            return [encode(a), [[encode(t) for t in triple] for triple in y]]

        return {
            "arms": len(curves),
            "tests": 3 * len(curves),
            "pairs": len(pairs),
            "delay_two_bounds": bounds,
            "archive_gap_floor": max(0, gap - 1),
            "selection_floor": m - 1,
            "min_abs_change_floor": e - 1,
            "paired_changes": slopes,
            "registered": {str(k): save(k) for k in CELL},
        }


def inputs():
    reg, fields, matched = response.load()
    assert reg["sha256"] == panel.PIN and matched == 340
    curves = panel.read(COMMON / "contraction/result.json", SURVEY)
    slopes = panel.read(COMMON / "loggate/response.json", SLOPES)
    assert curves["manifest"] == slopes["manifest"] == panel.PIN
    pairs = [(x, y) for x, y, *_ in slopes["slope_table"]["calibration"]]
    assert len(set(pairs)) == 98 and all(
        fields[x][:11] + (-3,) + fields[x][12:] == fields[y] and fields[x][11] == 0
        for x, y in pairs
    )
    assert [(fields[k][11], fields[k][15]) for k in CELL] == [
        (0, 0),
        (0, -4),
        (-3, 0),
        (-3, -4),
    ]
    ids = sorted({k for pair in pairs for k in pair})
    assert len(ids) == 196 and set(CELL) <= set(ids)
    tree = [s.region(reg, x) for x in s.SETTINGS[:2]]
    for info, name in zip(tree, ("calibration", "enlarged"), strict=True):
        assert info[2] == curves["settings"][name]["inside"]
    return tree, fields, ids, pairs


def mixture(info, fields):
    with ctx.workprec(response.PREC):
        U = [pulse(info, fields[k], 1118, 6)[1] for k in CELL]
        cols = [[row[d][2] for row in U] for d in range(6)]
        basis = arb_mat([[1] * 4, cols[2], cols[3], cols[4]])
        inv = basis.inv()
        assert basis.det() > arb("0.000037")
        assert max(sum(abs(v) for v in row) for row in inv.tolist()) < 134
        hold = (arb_mat([cols[5]]) * inv).tolist()[0]
        contrast = {str(d): [encode(x) for x in col] for d, col in enumerate(cols)}
        return {
            "contrast": contrast,
            "dates": [2, 3, 4],
            "determinant": encode(basis.det()),
            "inverse_norm_lt": 134,
            "extra": 5,
            "forecast": [encode(v) for v in hold],
        }


def radius(tree):
    from ...join import bridge

    src = panel.read(COMMON / "join/proof.json", JOIN)
    assert src["manifest"] == panel.PIN
    assert src["order"]["coordinates"] == list(map(list, z.ROWS))
    _, _, _, a, stops, _ = bridge.inputs()
    assert a[0][3] == a[3][0] == 1 and stops[0] == stops[3] + 1 == 13952
    centres = {k - BASE: p for k, p in zip(z.KEYS, z.ROWS, strict=True)}
    anchor = centres[CENTRE]
    dist = {k: F(z.d2(anchor, y), z.UNIT**2) for k, y in centres.items()}
    rad = []
    for info, id in zip(tree, ROOTS, strict=True):
        square = dist[id]
        assert sorted(k for k, t in dist.items() if t <= square) == info[2]
        assert sum(t == square for t in dist.values()) == 1
        rad.append(square)
    assert F(497, 1000) ** 2 < rad[0] < F(1, 4) and F(999, 1000) ** 2 < rad[1] < 1
    # Two reserved neighbourhoods disjoint from every named straight segment.
    for shift in [z.UNIT // 2, z.UNIT]:
        w = (anchor[0] - shift, *anchor[1:3])
        for p, q in combinations(z.ROWS, 2):
            u = tuple(a - b for a, b in zip(w, p[:3], strict=True))
            v = tuple(a - b for a, b in zip(q[:3], p[:3], strict=True))
            d = sum(x * x for x in v)
            a = max(0, min(d, sum(x * y for x, y in zip(u, v, strict=True))))
            assert (
                sum((x * d - y * a) ** 2 for x, y in zip(u, v, strict=True))
                > (19 * z.UNIT * d // 100) ** 2
            )
    durations = [2 * sqrt(float(v)) for v in rad]
    return {
        "centres": CENTRE,
        "occupied_rims": ROOTS,
        "inside": [info[2] for info in tree],
        "squared": [str(v) for v in rad],
        "flat_round_trips": durations,
        "unit_slope_times_eta": [-log(4 / 3) / (2 * pi * t) for t in durations],
        "fractional_slope_ratio": str(rad[1] / rad[0]),
        "ratio": float(rad[1] / rad[0]),
        "pairs_checked": 171,
        "named_segment_clearance_gt": "19/100",
        "common_intervals": stops[3],
        "affine_bound": str(F(1, stops[3])),
    }


def compare():
    tree, fields, _, pairs = inputs()
    clock = panel.read(COMMON / "calibration/single/result.json", SINGLE)
    assert clock["manifest"] == panel.PIN
    arms = {
        str(rim): evaluate(info, fields, pairs, rim)
        for info, rim in zip(tree, ROOTS, strict=True)
    }
    assert arms["1118"]["archive_gap_floor"] > 126_000_000
    return {
        "manifest": panel.PIN,
        "chart": JOIN,
        "clocks": SINGLE,
        "comparison": SURVEY,
        "slopes": SLOPES,
        "profiles": panel.HIST,
        "scale": SCALE,
        "marks": list(CELL),
        "geometry": radius(tree),
        "later_control": mixture(tree[1], fields),
        "separating_clock": {str(k): clock["homes"][str(k)] for k in (*ROOTS, CENTRE)},
        "arms": arms,
    }


if __name__ == "__main__":
    report = compare()
    (HERE / "result.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report["geometry"], report["later_control"])
