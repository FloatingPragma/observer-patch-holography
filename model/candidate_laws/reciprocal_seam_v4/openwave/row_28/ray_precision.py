"""Outward enclosures for the paired directional reader using only its inputs."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

SOURCE = Path(__file__).with_name("ten_rays.json")
OUT = Path(__file__).with_suffix(".json")


def paired(row, e, tol):
    # Positive magnitudes, with the published decimal rounding included.
    bounds = []
    for w in row:
        x = -arb(str(w))
        r = arb("5e-12")
        lo = (x - r) * (1 - tol) ** 2 / (1 + tol)
        hi = (x + r) * (1 + tol) ** 2 / (1 - tol)
        if not lo > 0:
            raise ValueError("unresolved timelike measurements")
        bounds.append((lo, hi))
    (u, U), (v, V) = bounds
    q = (-2 / (e**2 * (u + v))).union(-2 / (e**2 * (U + V)))
    slope = ((u - V) / (e * (u + V))).union((U - v) / (e * (U + v)))
    return q, slope


def enclose(rows, e, tol):
    if len(rows) != 10 or not e > 0 or not 0 <= tol < 1:
        raise ValueError("reader domain")
    q, t = zip(*(paired(row, e, tol) for row in rows), strict=True)
    g = [[arb(0) for _ in range(4)] for _ in range(4)]
    g[0][0] = q[0]
    L = [t[0]]
    for i in range(1, 4):
        a, b = q[2 * i - 1 : 2 * i + 1]
        g[i][i] = 2 * (a + b - 2 * q[0])
        g[i][0] = g[0][i] = (a - b) / 2
        L.append(2 * (t[2 * i - 1] - t[0]))
    for h, (i, j) in enumerate(combinations(range(1, 4), 2), start=7):
        g[i][j] = g[j][i] = 2 * (q[h] - q[2 * i - 1] - q[2 * j - 1] + q[0])
    minors = [arb_mat([r[:n] for r in g[:n]]).det() for n in range(1, 5)]
    if not all(d < 0 for d in minors):
        raise ValueError("unresolved inertia")
    border = arb_mat([r + [l_i] for r, l_i in zip(g, L, strict=True)] + [L + [arb(0)]])
    return g, L, border.det() / minors[-1]


def outward(x):
    scale = 10**7
    return [
        int((x.lower() * scale).floor().unique_fmpz()) / scale,
        int((x.upper() * scale).ceil().unique_fmpz()) / scale,
    ]


def report():
    raw = SOURCE.read_bytes()
    source = json.loads(raw, parse_float=str)
    directions = [[0, 0, 0]]
    for i in range(3):
        for sign in (1, -1):
            directions.append([sign * int(j == i) for j in range(3)])
    directions += [
        [int(j in pair) for j in range(3)] for pair in combinations(range(3), 2)
    ]
    assert [[float(a) for a in u] for u in source["directions"]] == [
        [1, *[v / 2 for v in u]] for u in directions
    ]
    cases = {}
    with ctx.workprec(160):
        for ppm in (10, 100, 1000):
            for name, panel in source["fields"].items():
                g, L, c = enclose(
                    panel["readings"], arb(source["step"]), arb(ppm) / 10**6
                )
                cases.setdefault(ppm, {})[name] = dict(
                    metric_time=outward(g[0][0]),
                    log_slope=[outward(l_i) for l_i in L],
                    contraction=outward(c),
                )
    return dict(
        ten_rays_sha256=sha256(raw).hexdigest(),
        relative_ppm={str(k): v for k, v in cases.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
