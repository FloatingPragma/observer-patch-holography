"""Bound observer contrasts and stopped times directly from the golden cell."""

import argparse
import importlib.util
from itertools import product
import json
from pathlib import Path

from mpmath import iv

HERE = Path(__file__).resolve().parent
helper = HERE.parent / "spatial_stationarity" / "certify.py"
spec = importlib.util.spec_from_file_location("spatial_bounds", helper)
spatial = importlib.util.module_from_spec(spec)
spec.loader.exec_module(spatial)
PORTS = (0, 5, 7, 1)
EDGES = spatial.EDGES
BOUND = spatial.enclose
STOCKS = list(product(range(3), repeat=4))
EPS = iv.mpf(1) / 32


def enumerate_arms(launch):
    turns = [spatial.rotation(edge) for edge in EDGES]
    arms = {}
    for sign in (-1, 0, 1):
        arms[sign] = {
            "word": [iv.mpf(0) for _ in range(4)],
            "first": [iv.mpf(0) for _ in range(6)],
            "read": [iv.mpf(0) for _ in range(9)],
            "receiver_strata": [iv.mpf(0) for _ in range(12)],
        }
    for word in range(16):
        frame = {p: iv.eye(3) for p in PORTS}
        if launch:
            frame[0] = turns[0]
        factors = []
        for j, (a, b) in enumerate(EDGES):
            overlap = frame[a].T * frame[b]
            negative = (word >> j) & 1
            factors.append(
                [
                    [
                        (1 + (1 - 2 * negative) * overlap[i, k] ** 2) / 2
                        for k in range(3)
                    ]
                    for i in range(3)
                ]
            )
            if negative:
                frame[a], frame[b] = turns[j] * frame[a], turns[j] * frame[b]
        base = [iv.mpf(0) for _ in range(3)]
        tangent = base.copy()
        f, g, h, k = factors
        for a, b, c, e in STOCKS:
            likelihood = f[a][b] * g[a][c] * h[e][b] * k[e][c]
            base[e] += likelihood / 81
            if a == 2 and b < 2 and c < 2:
                tangent[e] += (1 if b != c else -1) * likelihood / 6
        exterior = word >> 2
        for sign, table in arms.items():
            for e in range(3):
                weight = base[e] + sign * EPS * tangent[e]
                table["word"][exterior] += weight
                table["receiver_strata"][3 * exterior + e] += weight
                table["first"][3 * (exterior % 2) + e] += weight
                for out in range(3):
                    table["read"][3 * e + out] += weight * frame[1][out, e] ** 2
    return arms


def compare(left, right):
    def diff(key):
        return [b - a for a, b in zip(left[key], right[key], strict=True)]

    early = diff("first")
    assert all(x.a <= 0 <= x.b and abs(x).b < iv.mpf("1e-48") for x in early)
    read = diff("read")
    delta = diff("word")
    return {
        "sign_tv": BOUND(sum(abs(x) for x in delta) / 2),
        "resident_only_tv": BOUND(sum(abs(sum(read[i::3])) for i in range(3)) / 2),
        "prepared_and_resident_tv": BOUND(sum(abs(x) for x in read) / 2),
        "changed_contrast": BOUND(
            sum(x for i, x in enumerate(read) if i // 3 != i % 3)
        ),
    }


def generator(u, v):
    cross = iv.matrix(
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    )
    return -iv.pi * (iv.sqrt(2) * (u + v) + cross) / 20


def material_angles(conjugate):
    # Native generator from the two directed golden ports and their Lie bracket.
    phi = (1 + (-1 if conjugate else 1) * iv.sqrt(5)) / 2
    points = {
        1: iv.matrix([1, phi, 0]),
        5: iv.matrix([phi, 0, 1]),
        7: iv.matrix([-1, phi, 0]),
    }
    vectors = [generator(points[a], points[b]) for a, b in EDGES[2:]]
    u, v = vectors
    angle_u = iv.sqrt(sum(x**2 for x in u))
    angle_v = iv.sqrt(sum(x**2 for x in v))
    overlap = (sum(a * b for a, b in zip(u, v)) / (angle_u * angle_v)) ** 2
    w = 1 - 2 * iv.sin(angle_u / 2) ** 2 * iv.sin(angle_v / 2) ** 2 * (1 - overlap)
    c = 2 * w**2 - 1
    assert c.a > 0
    click = (1 - (8 * c**2 + 4 * c + 3) / 15) / 2
    return {"squared_axis_overlap": BOUND(overlap), "both_active_swap": BOUND(click)}


def focal_bounds(blank, launch):
    phi = (1 + iv.sqrt(5)) / 2
    center = iv.matrix([1, phi, 0])
    targets = [iv.matrix([0, 1, -phi]), iv.matrix([phi, 0, -1])]
    axes = [(v - center) / 2 for v in targets]
    turns = []
    for v in targets:
        x, y, z = generator(center, v)
        n = iv.sqrt(x * x + y * y + z * z)
        h = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        turns.append(iv.eye(3) + h * (iv.sin(n) / n) + h * h * ((1 - iv.cos(n)) / n**2))
    old = [spatial.rotation(edge) for edge in EDGES[2:]]
    registers = []
    for w, e in product(range(4), range(3)):
        state = iv.eye(3)[:, e]
        for i in range(2):
            if w & (1 << i):
                state = old[i] * state
        registers.append(state)

    def active(stock, axis):
        return (1 - sum(x * y for x, y in zip(stock, axis)) ** 2) / 2

    def bearing(pop, cross, order):
        masses = [iv.mpf(0), iv.mpf(0)]
        for weight, stock in zip(pop, registers):
            baseline = [active(stock, axes[i ^ cross]) for i in (0, 1)]
            p = baseline.copy()
            if order:
                i, j = order
                p[j] = (1 - p[i]) * p[j] + p[i] * active(
                    turns[i] * stock, axes[j ^ cross]
                )
            for i, h in enumerate(p):
                masses[i] += weight * h
        return masses

    def angle(masses):
        left, right = masses
        return iv.atan2(right - left, iv.sqrt(3) * (right + left))

    output = {}
    for cross in (0, 1):
        vals = {}
        for t in (-1, 1):
            for launched, arm in enumerate((blank, launch)):
                pop = arm[t]["receiver_strata"]
                for i, order in enumerate(((), (0, 1), (1, 0))):
                    vals[t, launched, i] = bearing(pop, cross, order)
                vals[t, launched, 3] = [
                    (a + b) / 2
                    for a, b in zip(vals[t, launched, 1], vals[t, launched, 2])
                ]
        for i, name in enumerate(("isolated", "8-first", "9-first", "balanced-order")):
            change = (angle(vals[1, 1, i]) - angle(vals[1, 0, i])) - (
                angle(vals[-1, 1, i]) - angle(vals[-1, 0, i])
            )
            output[f"{cross}/{name}"] = BOUND(change)
    return output


def run():
    blank = enumerate_arms(False)
    launch = enumerate_arms(True)
    waits = {}
    for sign, rows in blank.items():
        p = rows["word"]
        mean = p[1] + p[2] + 2 * p[3]
        waits[sign] = [mean / p[1], mean / p[3]]
    return {
        "dps": iv.dps,
        "source": compare(blank[-1], blank[1]),
        "local_launch_at_zero": compare(blank[0], launch[0]),
        "source_ratios": [BOUND(y / x) for x, y in zip(waits[-1], waits[1])],
        "material_rotations": [material_angles(i) for i in (False, True)],
        "focal_source_bearing_change": focal_bounds(blank, launch),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    path = HERE / "intervals.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == result
    print(
        "Verified interval bounds on the terminal signals, both timed responses and two material angles."
    )
