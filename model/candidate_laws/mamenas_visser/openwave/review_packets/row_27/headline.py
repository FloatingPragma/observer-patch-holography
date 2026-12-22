"""Compute the live screen response and independently reduce the midpoint probe receipts."""

from itertools import combinations, product, accumulate
from hashlib import sha256
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
G = (1 + math.sqrt(5)) / 2
VERT = (
    (0, 1, G),
    (1, G, 0),
    (-1, -G, 0),
    (0, -1, -G),
    (1, -G, 0),
    (G, 0, 1),
    (-G, 0, -1),
    (-1, G, 0),
    (0, 1, -G),
    (G, 0, -1),
    (-G, 0, 1),
    (0, -1, G),
)
NODES = (0, 5, 7, 1)
CONTACTS = ((0, 5), (0, 7), (1, 5), (1, 7))
REGION = {0, 5, 7}
STEP = 1 / 32
RISK = 0.01 / 8192


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(a, s):
    return tuple(x * s for x in a)


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(dot(a, a))


AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def turn(e, w):
    u, v = [VERT[i] for i in e]
    axis = scale(add(scale(add(u, v), math.sqrt(2)), cross(u, v)), -math.pi / 20)
    angle = norm(axis)
    n = scale(axis, 1 / angle)
    return add(
        add(scale(w, math.cos(angle)), scale(cross(n, w), math.sin(angle))),
        scale(n, dot(n, w) * (1 - math.cos(angle))),
    )


def native_rates(edges, active_rotation=True):
    touched = [i for i, e in enumerate(edges) if set(e) <= set(NODES)]
    p = [1 / 3 if i not in touched else 0.0 for i in range(len(edges))]
    dp = [0.0] * len(edges)
    for a, b, c, d in product(range(3), repeat=4):
        tangent = (1 / 6 if b != c else -1 / 6) if a == 2 and b < 2 and c < 2 else 0.0
        initial = dict(zip(NODES, (AXES[a], AXES[b], AXES[c], AXES[d])))
        histories = [(initial, 1.0)]
        for edge in CONTACTS:
            i, j = edge
            after = []
            for vec, freq in histories:
                active = max(0.0, (1 - dot(vec[i], vec[j]) ** 2) / 2)
                moved = dict(vec)
                if active_rotation:
                    moved[i] = turn(edge, vec[i])
                    moved[j] = turn(edge, vec[j])
                after.extend(((vec, freq * (1 - active)), (moved, freq * active)))
            histories = after
        assert abs(sum(v for _, v in histories) - 1) < 1e-13
        for i in touched:
            u, v = edges[i]
            prob = sum(z * (1 - dot(vec[u], vec[v]) ** 2) / 2 for vec, z in histories)
            p[i] += prob / 81
            dp[i] += prob * tangent
    return p, dp


def solve(matrix, rhs):
    rows = [list(row) + [y] for row, y in zip(matrix, rhs, strict=True)]
    n = len(rows)
    for j in range(n):
        pivot = max(range(j, n), key=lambda i: abs(rows[i][j]))
        rows[pivot], rows[j] = rows[j], rows[pivot]
        div = rows[j][j]
        assert abs(div) > 1e-10
        rows[j] = [v / div for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                m = row[j]
                rows[i] = [v - m * t for v, t in zip(row, rows[j])]
    return [r[-1] for r in rows]


def geometry_gradient(edges):
    faces = [
        f
        for f in combinations(range(12), 3)
        if all(e in edges for e in combinations(f, 2))
    ]
    assert len(faces) == 20

    def body(points):
        vol = area = 0.0
        for f in faces:
            a, b, c = [points[i] for i in f]
            w = len(set(f) & REGION) / 3
            vol += w * abs(dot(a, cross(b, c))) / 6
            area += w * norm(cross(sub(b, a), sub(c, a))) / 2
            face = scale(add(add(a, b), c), 1 / 3)
            for u, v in combinations(f, 2):
                if (u in REGION) != (v in REGION):
                    area += norm(cross(scale(add(points[u], points[v]), 0.5), face)) / 2
        return vol, area

    v0, _ = body(VERT)
    m = []
    for u, v in edges:
        delta = scale(sub(VERT[u], VERT[v]), 0.5)
        assert abs(norm(delta) - 1) < 1e-14
        row = [0.0] * 36
        for j in range(3):
            row[3 * u + j] = delta[j]
            row[3 * v + j] = -delta[j]
        m.append(row)
    m += [[axis[j] for _ in VERT for j in range(3)] for axis in AXES]
    m += [[c for p in VERT for c in cross(axis, p)] for axis in AXES]

    def variation(i, h):
        points = [list(p) for p in VERT]
        points[i // 3][i % 3] += h
        v, a = body(points)
        return a * (v0 / v) ** (2 / 3)

    grad = []
    for i in range(36):

        def central(h):
            return (variation(i, h) - variation(i, -h)) / (2 * h)

        grad.append((4 * central(0.0001) - central(0.0002)) / 3)
    return solve(list(zip(*m)), grad)[:30]


def combined(weights, boxes):
    intervals = [
        sorted((w * lo, w * hi)) for w, (lo, hi) in zip(weights, boxes, strict=True)
    ]
    return [sum(c) for c in zip(*intervals)]


def area_results(data):
    edges = list(map(tuple, data["edges"]))
    assert edges == [
        e
        for e in combinations(range(12), 2)
        if abs(norm(sub(VERT[e[0]], VERT[e[1]])) - 2) < 1e-10
    ]
    p, dp = native_rates(edges)
    grad = geometry_gradient(edges)
    slope = dot(grad, [2 * x / q for x, q in zip(dp, p)])
    blank, delta = native_rates(edges, False)
    pinching = dot(grad, [2 * x / q for x, q in zip(delta, blank)])
    assert abs(pinching) < 1e-12
    assert abs(slope + 0.025684821986) < 1e-8
    n = data["ruler_bank"]
    eps = math.sqrt(math.log(2 / RISK) / (2 * n))
    direct = []
    timed = []
    for abc, stopped in zip(data["direct"], data["stopped"], strict=True):
        assert len(abc) == len(stopped) == 3
        assert all(len(x) == 2 and sum(x) == n and min(x) >= 0 for x in abc)
        lo, blank, hi = [x[0] / n for x in abc]
        vals = [
            (hi - lo + 2 * a * eps) / (STEP * (blank + b * eps))
            for a, b in product((-1, 1), repeat=2)
        ]
        direct.append((min(vals), max(vals)))
        bounds = []
        for returns, chances, ticks in stopped:
            assert 0 < returns <= chances and 0 <= ticks <= chances
            rad = math.sqrt(math.log(2 / RISK) / (2 * chances))
            pmin = returns / chances - rad
            pmax = (returns - 1) / (chances - 1) + math.sqrt(
                math.log(2 / RISK) / (2 * (chances - 1))
            )
            bounds.append(
                ((ticks / chances - rad) / pmax, (ticks / chances + rad) / pmin)
            )
        vals = [-z * (1 / b - 1 / a) / STEP for a, z, b in product(*bounds)]
        timed.append((min(vals), max(vals)))
    da, dt = combined(grad, direct), combined(grad, timed)
    assert da[0] < slope < da[1] < 0 < dt[0] < -slope < dt[1]
    return dict(
        amplitude=slope,
        wait=-slope,
        pinching=pinching,
        amplitude_draw_99=da,
        wait_draw_99=dt,
    )


def lower_binomial(h, n):
    # Invert Pr_p[X>=h] = .01/(2*24), including the all-success boundary.
    alpha = 0.01 / 48
    if h == 0:
        return 0.0
    if h == n:
        return math.exp(math.log(alpha) / n)
    lo, hi = 0.0, h / n
    log_choose = math.lgamma(n + 1) - math.lgamma(h + 1) - math.lgamma(n - h + 1)
    for _ in range(55):
        p = (lo + hi) / 2
        term = math.exp(log_choose + h * math.log(p) + (n - h) * math.log1p(-p))
        tail = term
        for i in range(h, n):
            term *= ((n - i) / (i + 1)) * (p / (1 - p))
            tail += term
            if term < 1e-16 * max(tail, 1e-300):
                break
        if tail > alpha:
            hi = p
        else:
            lo = p
    return lo


def probe_results(data):
    assert (data["launcher"], data["collar"], data["receiver"], data["horizon"]) == (
        24664,
        24660,
        24825,
        96,
    )
    endpoints = {}
    for j, name in enumerate(("internal", "polarimeter")):
        curves = []
        bands = []
        sizes = []
        hits = []
        for mode, probe in product(range(4, 10), range(2)):
            h = data["events"][f"pair{mode}_probe{probe}"][j]
            n = sum(h)
            hit = n - h[-1]
            assert (
                len(h) == 98
                and h[0] == 0
                and min(h) >= 0
                and n == (1024 if mode < 8 else 4096)
            )
            sizes.append(n)
            hits.append(hit)
            curves.append([k / n for k in accumulate(h[:-1])])
            bands.append((lower_binomial(hit, n), 1 - lower_binomial(n - hit, n)))
        assert sum(sizes) == 24576 and hits[:8] == [
            1024,
            1024,
            1024,
            1024,
            0,
            1024,
            1024,
            1024,
        ]
        pure = [s * q / 12 for s in (1, -1, -1, 1) for q in (-1, 1)] + [0.0] * 4
        held = [0.0] * 8 + [1, -1, -1, 1]
        a, b = [list(map(lambda col: dot(w, col), zip(*curves))) for w in (pure, held)]
        pb, hb = combined(pure, bands), combined(held, bands)
        error = max(abs(x - y) for x, y in zip(a, b))
        allowed = sum(
            (abs(x) + abs(y)) * math.sqrt(math.log(48 / 0.01) / (2 * n))
            for x, y, n in zip(pure, held, sizes)
        )
        assert (
            hb[0] < a[-1] < hb[1] < 0
            and error < allowed
            and hits[8:] == [3023, 4096, 3356, 4096]
        )
        endpoints[name] = dict(
            held_hits=hits[8:],
            forecast=a[-1],
            held=b[-1],
            forecast_99=pb,
            held_99=hb,
            curve_error=error,
            curve_99_allowance=allowed,
        )
    return endpoints


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    raw = (HERE / "inputs.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "3f4cda79e91e9710d5f3c64bc80ec4018429db60a97581834323e393e243d65a"
    ), "Input integrity check failed"
    d = json.loads(raw)
    print(
        json.dumps(
            dict(row=27, area=area_results(d), probe=probe_results(d), histories=24576),
            sort_keys=True,
            allow_nan=False,
        )
    )
