"""Track a sharp lower and the electric current of its complete screened pattern."""

import argparse
from collections import Counter, deque
from fractions import Fraction as F
import json
from math import sin, cos, atan2
from pathlib import Path
import subprocess

from .short.search import LOW as MINIMUM
from ...catalogue_balance import listeners as native
from ...coherent_reference.measure import Q, swap_term
from ....row_31.loop_phase import loop_phase as phase

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
INDICES = [
    48718073,
    48718076,
    48718075,
    48717994,
    48717996,
    48717993,
    48717881,
    48718074,
    48718087,
    48718005,
    48717995,
    48693625,
]
SITES = [
    1553777120,
    1553777123,
    1553777122,
    1553777041,
    1553777043,
    1553777040,
    1553776928,
    1553777121,
    1553777134,
    1553777052,
    1553777042,
    1553752672,
]
EDGES = [(i, (i + 1) % 6) for i in range(6)] + [(i, i + 6) for i in range(6)]
FACE = (1,) * 6 + (0,) * 6
STOCKS = [5, 1, 4, 4, 4, 1, 1, 4, 4, 4, 4, 4]
FAST = [7, 0, 6, 4, 3, 2]
LOW = [1, 0, 5, 0, 7, 0, 6]
CLOSED = [1, 0, 1, -1, 2, 4, -1, 4, -1, -1, 3, 4, 5, 4]


def archive(collider):
    get = native.native(native.ARCHIVE, collider.resolve() / "docs/LSS")
    for i, x in zip(INDICES, SITES, strict=True):
        assert get(i)[0] == x
    for a, b in EDGES:
        i, j = INDICES[a], INDICES[b]
        _, p, _, rev, r, e = get(i)
        _, pp, _, back, k, f = get(j)
        s = p.index(j)
        t = rev[s]
        assert (pp[t], back[t]) == (i, s) and (r[7] >> s) & (k[7] >> t) & 1
        assert r[s + 4] >> 4 == k[t + 4] >> 4 in (0, 1) and e[s] == -f[t]
    for i in range(6):
        p = get(INDICES[i])[1]
        assert (p.index(INDICES[(i + 1) % 6]) + 1) % 3 == p.index(INDICES[(i - 1) % 6])


def star(i):
    return tuple(int(y == i) - int(x == i) for x, y in EDGES)


def cost(e, b):
    return (sum(x * x for x in e) + b * b - F(1, 3) * b * sum(e[:6])) / 36


def tags(e):
    q = [0] * 12
    for t, (x, y) in zip(e, EDGES, strict=True):
        q[x] += t
        q[y] -= t
    return tuple(q)


def distance(cap, limit):
    # Every sharp exchange with different charge gives one outgoing edge.
    start = star(0)
    count = Counter({start: 1})
    dist = {start: 0}
    todo = deque([start])
    while todo:
        e = todo.popleft()
        if dist[e] == limit:
            continue
        q = tags(e)
        for j, (x, y) in enumerate(EDGES):
            if q[x] == q[y]:
                continue
            h = list(e)
            h[j] += q[y] - q[x]
            h = tuple(h)
            if cap is not None and sum(t * t for t in h) > cap:
                continue
            if h not in dist:
                dist[h] = dist[e] + 1
                todo.append(h)
            if dist[h] == dist[e] + 1:
                count[h] += count[e]
    return [
        dict(length=n, words=count[e], cycle=sum(e[:6]) // 6)
        for e, n in dist.items()
        if tags(e) == tags(star(1))
    ]


def turns(words):
    return [6 * (t // 6) + (t + i) % 6 for i, word in enumerate(words) for t in word]


def pulse(chart, ops):
    v = phase.Vacuum(chart).visibility(chart, [], ops, 18)
    records = []
    for sign in (-1, 0, 1):
        bias = tuple(a + sign * 3 * c for a, c in zip(star(0), FACE, strict=True))
        value = phase.phase_kappa(chart, bias, [], ops)
        assert value == phase.phase_kappa_from_records(chart, bias, [], ops)
        x, y = phase.reading(v, float(value / 18))
        records.append(
            dict(
                source=3 * sign,
                theta=str(value / 18),
                X=round(float(x), 12),
                Y=round(float(y), 12),
            )
        )
    return dict(visibility=round(v, 12), fringes=records)


def run(collider=None):
    first = distance(None, 6)
    cheap = distance(7, 7)
    assert first == [dict(length=6, words=20, cycle=1)]
    assert cheap == [dict(length=7, words=4, cycle=0)] and not distance(6, 1000)
    chart = phase.FieldChart(range(12), EDGES, [[(i, 1) for i in range(6)]], [1])
    results = {}
    checks = []
    programs = dict(
        least_peak=turns([LOW] * 6),
        shortest=turns([FAST] * 6),
        alternate=turns([FAST, LOW] * 3),
        returned=CLOSED,
        minimum=[-1 if x == "." else ord(x) - 97 for x in MINIMUM],
    )
    programs["spoke"] = [7, -1, 7]
    for key, program in programs.items():
        before = []
        e = list(star(0))
        b = F(0)
        labels = STOCKS.copy()
        ops, waits, trace = [], [], []
        current = [0] * 12
        moves = age = 0
        peak = F(1, 12)

        def record():
            assert tags(e) == tuple(Q[x] for x in labels)
            trace.append(
                dict(links=list(map(str, e)), B=str(b), lower=SITES[labels.index(5)])
            )

        record()
        for j in program:
            if j < 0:
                before.append((tuple(e), current.copy()))
                waits.append(
                    dict(
                        signed_sum=str(sum(e[:6])),
                        B=str(b),
                        lower=SITES[labels.index(5)],
                        lower_count=labels.count(5),
                        screened=any(tags(e) == tags(star(i)) for i in range(6)),
                    )
                )
                b -= sum(e[:6]) * F(1, 3)
                for n in range(6):
                    e[n] += b / 3
                age += 1
            else:
                x, y = EDGES[j]
                if j < 6:
                    moves += int(labels[x] == 5) - int(labels[y] == 5)
                t = swap_term(labels[x], labels[y])
                labels[x], labels[y] = t.left, t.right
                e[j] += t.flux
                current[j] += t.flux
                ops.append((tuple(t.flux if i == j else 0 for i in range(12)), age + 1))
            record()
            peak = max(peak, cost(e, b))
        assert labels == STOCKS and moves == (0 if key == "spoke" else 6)
        assert tuple(current) == tuple(current[0] * v for v in FACE)
        assert cost(e, b) - F(1, 12) >= 0
        checks.append(trace)
        terms = [
            sum(
                (z - y) * (t + u)
                for z, y, t, u in zip(current, issued, h, star(0), strict=True)
            )
            for h, issued in before
        ]
        clocks = pulse(chart, ops)
        assert sum(terms, F(0)) / 108 == F(clocks["fringes"][1]["theta"])
        if key in ("returned", "minimum"):
            assert e == list(star(0)) and b == 0
            assert current[0] == 3 and clocks["visibility"] == 1.0
            assert len({r["theta"] for r in clocks["fringes"]}) == 1

        if key in ("returned", "minimum", "spoke"):
            assert not any(row["screened"] for row in waits)
            assert all(
                r["theta"] == str(sum(terms, F(0)) / 108) for r in clocks["fringes"]
            )
            assert clocks["visibility"] == 1.0
        results[key] = dict(
            program=program,
            waits=waits,
            exchanges=len(ops),
            lower_laps=moves // 6,
            transported_thirds=-current[0],
            peak=str(peak),
            excess_at_end=str(cost(e, b) - F(1, 12)),
            final=trace[-1],
            action_terms=list(map(str, terms)),
            **clocks,
        )
    if collider:
        archive(collider)
        data = dict(
            sites=SITES,
            initial=star(0),
            stocks=STOCKS,
            edges=[[SITES[x], SITES[y]] for x, y in EDGES],
            programs=list(programs.values()),
        )
        actual = json.loads(
            subprocess.check_output(
                ["node", HERE / "meter.mjs", collider], input=json.dumps(data).encode()
            )
        )
        assert actual == checks
    control = {}
    for name in ("spoke", "returned", "minimum"):
        r = results[name]
        n = len(r["waits"])
        fixed = F(r["fringes"][1]["theta"])

        def read(screen_price=F(0), lower_price=F(0)):
            # The delayed arm has a screened pattern for n extra counts.
            correction = sum(
                (1 - v["screened"]) * screen_price
                + (STOCKS.count(5) - v["lower_count"]) * lower_price
                for v in r["waits"]
            )
            angle = float(fixed + correction / 3)
            x = round((1 + cos(angle)) / 2, 12)
            y = round((1 - sin(angle)) / 2, 12)
            recovered = (atan2(1 - 2 * y, 2 * x - 1) - float(fixed)) * 3 / n
            assert abs(float(correction / n) - recovered) < 1e-11
            return dict(X=x, Y=y, fitted=round(recovered, 10))

        control[name] = dict(
            field_only=read(F(0)),
            extra_on_screen=read(F(1, 12)),
            extra_on_lower=read(lower_price=F(1, 12)),
        )
        assert control[name]["field_only"] == control[name]["extra_on_lower"]
        assert control[name]["field_only"]["Y"] == r["fringes"][1]["Y"]
    return dict(
        extra_price_controls=control,
        manifest_sha256=native.MANIFEST,
        indices=INDICES,
        sites=SITES,
        fastest=first,
        under_seven=cheap,
        measurements=results,
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    assert OUT.read_text() == body
    print("Verified pattern transfers, signed currents and loop readouts.")
