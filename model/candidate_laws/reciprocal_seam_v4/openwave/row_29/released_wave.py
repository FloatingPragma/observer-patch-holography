"""A free wake after two sharp transfers and their inverses on the r3000 chart."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from ..row_26 import rail_flux

OUT = Path(__file__).with_suffix(".json")
PREFIX = 1597170000


def link(a, b):
    return PREFIX + a, PREFIX + b


JUMPS = {link(7784, 7787): 4, link(7739, 7738): -4}
START = link(7767, 7765)
NEAR = link(7772, 7775)
NEXT = link(7763, 7762)
FAR = link(7808, 7811)
DARK = link(7457, 7434)
TAPS = (START, NEAR, NEXT, FAR, DARK)


def region():
    archive = json.loads(rail_flux.OUT.read_text())
    g = rail_flux.Chart({a: v for a, *v in archive["adjacency"]})
    source = {g.face(u, v) for a, b in JUMPS for u, v in ((a, b), (b, a))}
    distance = dict.fromkeys(source, 0)
    for d in range(3):
        for i in [j for j in distance if distance[j] == d]:
            for a, b in g.boundary[i]:
                distance.setdefault(g.face(b, a), d + 1)
    return g, distance


def jump(e, sign):
    for (a, b), j in JUMPS.items():
        e[a, b] += sign * j
        e[b, a] -= sign * j


def advance(g, e, flux, retention=1):
    h = F(1, 3)
    b = [
        retention * f - h * sum(e[d] for d in bd)
        for bd, f in zip(g.boundary, flux, strict=True)
    ]
    out = e.copy()
    for i, bd in enumerate(g.boundary):
        for x, y in bd:
            out[x, y] += h * b[i] / g.area[i]
            out[y, x] -= h * b[i] / g.area[i]
    return out, b


def replay(g, retention=1):
    """Difference from the parked copy. No exterior face can respond by write 3."""
    e = defaultdict(F)
    jump(e, 1)
    e, b = advance(g, e, [F()] * len(g.area))
    jump(e, -1)
    trace = [(e, b)]
    for _ in range(3):
        trace.append(advance(g, *trace[-1], retention))
    return trace


def decode(x, y, z, w, magnetic):
    """Source E at release, near E at 1,2,3, near integrated B at 1."""
    k = y / x
    a = (z / x + 13 * k**2) / (2 * k)
    c = (w / x + 39 * a * k**2 - 253 * k**3 / 2) / (2 * k) - 3 * a**2 / 2
    v = y / magnetic
    return k, a, c, k / v, v


def inputs(g, trace):
    return (
        trace[0][0][START],
        *(e[NEAR] for e, _ in trace[1:]),
        trace[1][1][g.index[NEAR]],
    )


def predict(g, x, k, a, c, u, v):
    """Seam forecast by a face-only second-order recurrence from one scale."""
    prev = [F()] * len(g.area)
    now = prev.copy()
    for (i, j), value in JUMPS.items():
        now[g.index[i, j]] -= x * value / 4
        now[g.index[j, i]] += x * value / 4
    assert u * v == k
    for t in range(4):
        yield (
            now,
            [(s - p) * area / v for s, p, area in zip(now, prev, g.area, strict=True)],
        )
        if t == 3:
            return
        lap = [
            sum(
                now[i] - (now[g.index[b, a]] if (b, a) in g.index else 0) for a, b in bd
            )
            / g.area[i]
            for i, bd in enumerate(g.boundary)
        ]
        prev, now = (
            now,
            [
                a * r + c * p - k * laplacian
                for r, p, laplacian in zip(now, prev, lap, strict=True)
            ],
        )


def report():
    g, distance = region()
    trace = replay(g)
    erase = replay(g, 0)
    params = decode(*inputs(g, trace))
    for (e, b), (w, forecast) in zip(
        trace, predict(g, inputs(g, trace)[0], *params), strict=True
    ):
        assert b == forecast
        for d, i in g.index.items():
            j = g.index.get(d[::-1])
            assert e[d] == w[i] - (w[j] if j is not None else 0)
    rows = []
    for d in TAPS:
        i = g.index[d]
        dst = {}
        if d != DARK:
            tips = dict(g.boundary[i])
            a, b = d
            order = []
            for _ in range(6):
                order.append((a, b))
                a, b = b, tips[b]
            assert (a, b) == d and len(set(order)) == len(tips) == 6
            dst["hexagon"] = [a for a, b in order]
            if distance[i]:
                latest = trace[distance[i] - 1][0]
                dst["incoming"] = [str(latest[f]) for f in order]
        rows.append(
            dict(
                tap=list(d),
                ring=distance[i],
                **dst,
                electric=[str(e[d]) for e, _ in trace],
                magnetic_flux=[str(b[i]) for _, b in trace],
                erase_electric=[str(e[d]) for e, _ in erase],
            )
        )
    return dict(
        registration=json.loads(rail_flux.OUT.read_text())["chart_sha256"],
        rings=[sum(r == n for r in distance.values()) for n in range(4)],
        coefficients=dict(
            zip(("k", "a", "c", "u", "v"), map(str, params), strict=True)
        ),
        listeners=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
