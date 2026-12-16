"""Return a colour mark over each edge pair of the 1235 curvature survey."""

from functools import cache
from itertools import pairwise
import json
from math import pi
from pathlib import Path

import numpy as np

from ... import charts
from ..row_26 import charge_profile as cp, survey_rank as sr

OUT = Path(__file__).with_suffix(".json")
NAMES = "123456XY"
PAIR_NAMES = "12356XY"
PREPARATIONS = ("F", "R", "V0", "U")


def program():
    sheet = cp.guide.registration()["1235"]
    # The second spoke starts vacant. Keep the one original colour at X.
    s, cal, x, loc = cp.guide.open_guide(sheet, [3, 2], [1, 0])
    steps = []
    for visit in cal:
        pairs = {}
        for i, j in visit:
            a = str(i)
            b = str(j) if j else {2: "Y", 3: "X"}[i]
            pairs[a] = b
            pairs[b] = a
        steps.append(pairs)
    return s, steps, x, (loc == 1).T


def inputs():
    return np.array(
        [
            cp.cb.ID / 20 + arm * d / (40 if name == "U" else 4096)
            for name, d in zip(PREPARATIONS, cp.directions(), strict=True)
            for arm in [1, -1]
        ]
    )


def earliest(steps, a, b):
    """Earliest outward schedule after cut six, and the first return."""
    layer = {
        frozenset((p, q)): i for i, visit in enumerate(steps) for p, q in visit.items()
    }
    path = {a: a}
    while b not in path:
        old = len(path)
        for p in list(path):
            for visit in steps:
                if p in visit:
                    q = visit[p]
                    path.setdefault(q, path[p] + q)
        assert len(path) > old
    route = path[b]
    t = 6
    hops = []
    for i, j in pairwise(route + route[:-1][::-1]):
        t = t + 1 + (layer[frozenset((i, j))] - t) % len(steps)
        hops.append(t)
    assert hops[-1] - hops[0] == len(steps) * (len(route) - 1)
    return route, hops


def mark():
    # Receiver B books a half turn on the already detected colour.
    ray = charts.booked_generators()[0, :3, :3]
    change = charts.pulse(1, pi)[:3, :3]
    return float(1 - np.trace(ray @ change @ ray @ change.conj().T).real)


def odds(steps, route, hops):
    g = pi / 4
    w = np.hypot(g, 1 / 216)
    p = (g * np.sin(w) / w) ** 2
    path = route + route[:-1][::-1]
    stays = sum(
        path[i] in steps[(t - 1) % len(steps)]
        for i, (s, e) in enumerate(pairwise(hops), 1)
        for t in range(s + 1, e)
    )
    return stays, float(p ** len(hops) * (1 - p) ** stays)


@cache
def panels():
    return list(sr.panel(PAIR_NAMES)["weights"])


def compare():
    s, steps, x, masks = program()
    gates = cp.guide.gates(s)

    def advance(y, i):
        return cp.guide.advance(gates[(i - 1) % len(steps)], y)

    start = {0: x}
    for i in range(1, 9):
        start[i] = advance(start[i - 1], i)
    entries = {}
    rho = inputs()
    for pair in panels():
        for a, b in (pair, pair[::-1]):
            route, hops = earliest(steps, a, b)
            stop = hops[0] - 1
            turn = hops[len(route) - 2]
            first, last = [masks[NAMES.index(key)][:, None] for key in (a, b)]
            y = start[stop] * first
            ready = y.conj().T @ y
            # No projection in either leg. Both sharp flags have to succeed.
            for i in range(stop + 1, hops[-1] + 1):
                y = advance(y, i)
                if i < turn:
                    assert np.max(abs(y * last)) < 1e-14
                elif i == turn:
                    y *= last
                elif i < hops[-1]:
                    assert np.max(abs(y * first)) < 1e-14
            z = y * first
            effect = z.conj().T @ z
            waits, p = odds(steps, route, hops)
            np.testing.assert_allclose(effect, ready * p, rtol=0, atol=2e-14)
            launch = np.einsum("kij,ji->k", rho, ready).real
            rates = mark() * np.einsum("kij,ji->k", rho, effect).real
            assert rates.min() > 0
            entries[a + b] = dict(
                route=route,
                hops=hops,
                waits=waits,
                tag_count=turn,
                return_gap=hops[-1] - hops[0],
                joint=rates.tolist(),
                ready=launch.tolist(),
                per_ready=p * mark(),
            )
    return entries


def report():
    data = compare()
    return dict(
        manifest=json.loads(cp.guide.guide.OUT.read_text())["manifest"],
        labels=NAMES,
        names=[sr.points()[k][0] for k in NAMES],
        settings=[n + arm for n in PREPARATIONS for arm in ("+", "-")],
        mark_probability=mark(),
        minimum=min(min(e["joint"]) for e in data.values()),
        trials=data,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
