"""Bound lost pair assignments even for coherently chosen matchings."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ..field_tags import study as src
from ..field_tags.isolation import audit
from ..mobile_partner import measure as old
from ..neutral_identity import measure as last

from ...check_readings import check

TOL = {"mean": 500, "occupation": 500}


HERE = Path(__file__).parent
UNIT = old.UNIT
ACTIVE = (29, 70)
ALIAS = ((13, 15), (14, 17), (29, 31))


def readings(stock):
    return [int(src.Q[z]) for z in stock]


def exchange(stock, route):
    out = list(stock)
    for a, b in route:
        v = src.swap_term(out[a], out[b])
        assert v.amplitude == 1
        out[a], out[b] = v.left, v.right
    return out


def price(meter, q):
    return int(
        sum(
            a * q[j] * meter.exact[i, j]
            for i, a in enumerate(q)
            if a
            for j in range(len(q))
            if q[j]
        )
    )


def words(g, x):
    q = readings(x)
    edges = sorted((i, j) for i in g for j in g[i] if i < j and q[i] != q[j])

    def visit(i, taken, route):
        for k in range(i, len(edges)):
            a, b = edges[k]
            if a in taken or b in taken:
                continue
            extra = route + ((a, b),)
            yield extra
            yield from visit(k + 1, taken | {a, b}, extra)

    return visit(0, set(), ())


def verify_assignment(g, x):
    weak = [i for i, z in enumerate(x) if z in (4, 5)]
    tips = {i for i, z in enumerate(x) if z == 1}
    assert tips == set(src.TIPS) or tips == (set(src.TIPS) - {29}) | {70}
    pairs = [(33, 35), (14, 15), (29 if 29 in tips else 70, 31)]
    # Equal-charge rounds only exchange identical numerical weak answers,
    # empty stations, or a pair with a known odd colour sign.
    assert all(set(g[i]) <= tips | set(weak) for i in weak if x[i] == 4)
    assert all(
        tuple(sorted(e)) in [(33, 35), (14, 15), (29, 31)]
        for e in g.subgraph(tips).edges
    )
    valid = [
        p
        for p in permutations(weak, 3)
        if all(
            nx.is_connected(g.subgraph([w, *t])) for w, t in zip(p, pairs, strict=True)
        )
        and nx.is_connected(g.subgraph(tips | set(p)))
    ]
    assert valid == [(32, 17, 70 if 29 in tips else 29)]
    return [2 + src.Q[x[i]] for i in valid[0]]


def search(g, meter, x):
    y = exchange(x, [ACTIVE])
    stocks = [x, y]
    targets = [price(meter, readings(z)) for z in stocks]
    cuts = verify_assignment(g, x)
    assert verify_assignment(g, y) == cuts
    raw = []
    for k, z in enumerate(stocks):
        for route in words(g, z):
            if route == (ACTIVE,):
                continue
            w = exchange(z, route)
            p = price(meter, readings(w))
            raw.append((p, k, route, readings(w)[13]))
    alias = [(k, a) for p, k, a, _ in raw if p in targets]
    assert not alias or alias == [(1, ALIAS)] and x[32] == x[17] == 5
    full = [(abs(p - t), a) for p, k, a, occ in raw for t in targets]
    entries = [
        (p - t, k, a, h)
        for p, k, a, occ in raw
        if not occ
        for h, t in enumerate(targets)
    ]
    assert min(u for u, *_ in entries) > -2 * 18 * meter.den
    return (
        targets,
        cuts,
        entries,
        dict(
            counts=[sum(k == j for _, k, _, _ in raw) for j in (0, 1)],
            veto=sum(bool(z) for *_, z in raw),
            aliases=len(alias),
            bare=str(F(min(full)[0], 18 * meter.den)),
            two=str(F(min(d for d, a in full if len(a) <= 2), 18 * meter.den)),
        ),
    )


def closest(lines, entries, den):
    # Floor each term at 10^-15. At most 2 incoming, 5 outgoing
    # and one exact stationary difference, irrespective of the number of copies.
    assert 6 * lines[0] > 2 * lines[-1] + 2 * UNIT + 10
    eligible = sorted((p * UNIT // den, i) for i, (p, *_) in enumerate(entries))
    costs = np.array([u for u, _ in eligible], dtype=np.int64)
    out = [
        (sum(lines[i] for i in v), v)
        for n in range(6)
        for v in combinations_with_replacement(range(26), n)
        if sum(lines[i] for i in v) <= 2 * lines[-1] + 2 * UNIT + 10
    ]
    amounts = np.array([s for s, _ in out], dtype=np.int64)
    results = []
    for n in range(3):
        best = None
        for incoming in combinations_with_replacement(range(26), n):
            goal = sum(lines[i] for i in incoming) - amounts
            ix = np.searchsorted(costs, goal)
            for d in (-1, 0):
                a = (ix + d).clip(0, len(costs) - 1)
                gap = abs(costs[a] - goal)
                loc = int(gap.argmin())
                candidate = (int(gap[loc]), eligible[a[loc]][1], incoming, out[loc][1])
                if best is None or best > candidate:
                    best = candidate
        v, j, inn, outgoing = best
        p, k, a, h = entries[j]
        assert 10 < v < UNIT // 100
        results.append(
            dict(
                floor=v - 10,
                start=k,
                compare=h,
                route=[list(e) for e in a],
                change=str(F(p, den)),
                before=[u + 1 for u in inn],
                after=[u + 1 for u in outgoing],
            )
        )
    return results


def control(g):
    # Same exterior service, two different protected charge signs.
    core = {35, 33, 34, 17, 29, 31, 32, 14, 15}
    initial = [int(i in core - {35, 17, 32}) for i in range(80)]
    initial[35] = initial[17] = 6
    assert {(i, j) for i in (35, 17) for j in g[i] if not initial[j]} == {
        (35, 32),
        (17, 19),
    }
    paths = []
    for flag in ["L", "U"]:
        x = initial.copy()
        for a, b, letter in [(35, 32, "L"), (17, 19, flag)]:
            term = next(
                t for t in src.repair_terms(6, 0) if (t.left == 5) == (letter == "L")
            )
            x[a], x[b] = term.left, term.right
        y = exchange(x, [(32, 70)])
        assert y[32] == 0 and y[70] == 4 and readings(x) == readings(y)
        part = sorted(
            len(b)
            for b in nx.connected_components(
                g.subgraph({i for i, z in enumerate(y) if z and i != 19})
            )
        )
        assert part == [3, 6]
        paths.append(part)
    return dict(edge=[32, 70], split=paths, write=0)


def contrast(g, meter, x):
    assert x[32] == x[17] == 5
    y = exchange(x, [ACTIVE])
    z = exchange(y, ALIAS)
    assert z[13] == 1 and price(meter, readings(z)) == price(meter, readings(x))
    # Signed outcomes on the two copies of the collision.
    assert nx.is_connected(g.subgraph((audit.CORE - {15}) | {13}))
    assert not nx.is_connected(g.subgraph([13, 14, 17]))
    charges = readings(x)
    V = meter.exact @ np.array(charges)
    num = 0
    for i, j in (ACTIVE, *ALIAS):
        h = charges[j] - charges[i]
        num += h * (h * meter.den + 2 * (V[i] - V[j]))
        charges[i], charges[j] = charges[j], charges[i]
    assert charges == readings(z)
    return str(F(int(num), 18 * meter.den))


def interferometer(meter, x):
    records = []
    for a, b in (ACTIVE, (13, 15)):
        moved = exchange(x, [(a, b)])
        assert moved != x and exchange(moved, [(a, b)]) == x
        shift = src.swap_term(x[a], x[b]).flux
        q = readings(x)
        q[32], q[70] = -3, 0
        V = meter.exact @ np.array(q)
        full = F(int(shift * (shift * meter.den + 2 * (V[a] - V[b]))), 18 * meter.den)
        observed = []
        for mark in [False, True]:
            # Integer amplitudes in units 2^(-n/2), retaining the
            # auxiliary bit and electric write before interference.
            amps = {(0, tuple(x), 0, 0): 1}
            chances = []
            for step in range(3):
                out = defaultdict(int)
                for (coin, z, h, tag), weight in amps.items():
                    for new in range(2):
                        y = list(z)
                        write = 0
                        if new:
                            term = src.swap_term(z[a], z[b])
                            y[a], y[b] = term.left, term.right
                            write = term.flux
                        key = int(y == moved)
                        assert h + write == key * shift
                        label = key if mark and step == 0 else tag
                        out[new, tuple(y), h + write, label] += weight * (-1) ** (
                            coin * new
                        )
                amps = out
                assert sum(t * t for t in amps.values()) == 2 ** (step + 1)
                chances.append(
                    sum(t * t for (_, y, _, _), t in amps.items() if list(y) == moved)
                    / 2 ** (step + 1)
                )
            observed.append(chances)
        assert observed == [[0.5, 0.5, 1], [0.5, 0.5, 0.5]]
        records.append(
            dict(edge=[a, b], price=str(full), free=observed[0], marked=observed[1])
        )
    return records


def run(mounted=False):
    path = last.HERE / "result.json"
    header = json.loads(path.read_bytes())
    t, C, A, D, _, sha = old.source.chart(1, mounted)
    assert (
        sha == header["archive_sha256"]
        and old.source.PINS[0] == header["manifest_sha256"]
    )
    g = nx.Graph(t.seams)
    meter = src.Meter(g)
    field = src.loc.Field(C.toarray(), A, t.seams, 1)
    den = 18 * meter.den
    lines = old.line_prices(mounted, sha)
    rows = []
    for x in sorted(audit.source(g), key=lambda x: (-x[32], -x[17])):
        word = "".join("L" if x[i] == 5 else "U" for i in (32, 17))
        prices, cuts, entries, record = search(g, meter, x)
        windows = closest(lines, entries, den)
        j = t.seams.index(ACTIVE)
        f = 3 * int(x[32] == 4) * field.write[:, t.seams.index((32, 70))]
        initial = np.array(readings(x))
        initial[[32, 70]] = [-3, 0]
        steady = meter.exact @ initial
        grad = float(steady[29] - steady[70]) / meter.den
        current = src.swap_term(x[29], x[70]).flux
        # Immediately after both services, before any extra free count.
        z = f + current * field.write[:, j]
        change = float(F(prices[1] - prices[0], den)) + 2 * field.nu @ (
            abs(z) ** 2 - abs(f) ** 2
        )
        assert abs(change - (current**2 + 2 * current * grad) / 18) < 1e-11
        assert np.linalg.norm(z - current * field.write[:, j] - f) < 1e-12
        rows.append(
            dict(
                word=word,
                trials=interferometer(meter, x),
                cuts=list(map(int, cuts)),
                prices=[str(F(p, den)) for p in prices],
                write=int(current),
                mean=round(change * UNIT),
                occupation=round(np.vdot(f, f).real * UNIT),
                windows=windows,
                **record,
            )
        )
    return dict(
        **{
            k: header[k]
            for k in ["release", "seed", "archive_sha256", "manifest_sha256"]
        },
        prior_sha256=old.source.digest(path),
        unit=UNIT,
        active=list(ACTIVE),
        alias=[list(a) for a in ALIAS],
        alias_bill=contrast(
            g, meter, next(x for x in audit.source(g) if x[32] == x[17] == 5)
        ),
        control=control(g),
        rows=rows,
    )


if __name__ == "__main__":
    r = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(path.read_text()), TOL)
    print("Verified four openings, matching rounds and work windows.")
