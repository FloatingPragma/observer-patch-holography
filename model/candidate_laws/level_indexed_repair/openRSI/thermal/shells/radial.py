"""Compare two transfer gradients, local receipt clocks and releases. See RADIAL.md."""

from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import pi, sqrt
import json

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "contact_chart.py"))
C = G["CENTER"]
PRED = sqrt(3) / (2 * pi)
BANDS = ((4, 6), (6, 8), (8, 10), (10, 11))
SHA = "e1e93493ce4eb579c161ac3f05a68d0356ffa2433b5a09897069694a8c84edd9"


def read():
    raw = decompress((HERE / "radial.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    sink, header, blank, rows = json.loads(raw)
    links = {u: [v, w, y] for u, v, w, y, h in header}
    hand = {u: h for u, v, w, y, h in header}
    return sink, links, hand, blank, rows


def complex_at(x):
    return (x[0] + 1j * sqrt(3) * x[1]) / 2


def gradients(links, X, donors, books, Q, use_ticks, average):
    offsets = [X[s] for s in donors]
    z = {u: complex_at(x) for u, x in X.items()}
    inverse = {x: u for u, x in X.items()}

    def field(u, s):
        b = books[s]
        if use_ticks:
            values = [(sum(b[u][3:]) - sum(b[v][3:])) / 3 for v in links[u]]
        else:
            values = [b[u][i] - b[u][i + 3] for i in range(3)]
        return (
            sum((z[v] - z[u]) * k for v, k in zip(links[u], values, strict=True))
            * 2
            / (3 * Q)
        )

    def f(u, s):
        if not average:
            return field(u, s)
        return field(u, s) / 2 + sum(field(v, s) for v in links[u]) / 6

    entries = []
    for u, x in X.items():
        r2 = G["norm"](x)
        if not 16 <= r2 < 121:
            continue
        around = [inverse[G["add"](x, t)] for t in offsets]
        w = z[u].conjugate()
        base = f(u, C) * w
        moved = sum(f(u, s) * z[s] for s in donors) * w**2 / 18
        readout = (
            -sum(f(v, C) * z[s] for v, s in zip(around, donors, strict=True))
            * w**2
            / 18
        )
        entries.append((u, r2, base, moved, readout))
    return entries


def bands(entries, rings=False):
    fields = []
    for a, b in [(k, k + 1) for k in G["RINGS"]] if rings else BANDS:
        group = [
            t for t in entries if (t[1] == a * a if rings else a * a <= t[1] < b * b)
        ]
        fields.append(
            (
                len(group),
                *[sum(t[k] for t in group) / len(group) / PRED for k in (2, 3, 4)],
            )
        )
    return fields


def audit(links, hand, sink, b, grants):
    # Exact uniqueness certificate. Each other clearing is bounded by
    # this one, and a nonempty difference would have a last-door cycle.
    last = {}
    for u, row in b.items():
        assert len(row) == 6 and all(isinstance(x, int) and x >= 0 for x in row)
        issued = sum(row[:3])
        assert issued - sum(row[3:]) == grants.get(u, 0)
        n, h = divmod(issued, 3)
        for k, v in enumerate(links[u]):
            assert row[k] == n + int((k - hand[u]) % 3 < h)
            intake = 0 if v == sink else b[v][links[v].index(u)]
            assert row[k + 3] == intake
        if issued:
            last[u] = links[u][(hand[u] + issued - 1) % 3]
    finished = {sink}
    for start in last:
        u = start
        active = set()
        while u not in finished:
            assert u not in active
            active.add(u)
            u = last[u]
        finished.update(active)
    return sum(sum(row[:3]) for row in b.values())


def first(links, hand, launch, b, drops):
    for u, (w, pos, v, at) in zip(launch, drops, strict=True):
        assert u == w
        assert pos == sum(b.get(u, [])) and at == sum(b.get(v, []))
        assert v == links[u][(hand[u] + sum(b.get(u, [])[:3])) % 3]
    return [row[2] for row in drops]


def magnitudes(links, X, b, ticks, avg):
    # Unit chart with integer coordinates (a,b) meaning (a+i sqrt(3)b)/2.
    # Squared length determined entirely by the local contact fan.
    def vector(u):
        f = g = 0
        for k, v in enumerate(links[u]):
            if ticks:
                count = sum(b[u][3:]) - sum(b[v][3:])
            else:
                count = b[u][k] - b[u][3 + k]
            a, c = G["add"](X[v], X[u], -1)
            f += a * count
            g += c * count
        return f, g

    def size(u):
        a, c = vector(u)
        if avg:
            a *= 3
            c *= 3
            for v in links[u]:
                f, g = vector(v)
                a += f
                c += g
        return a * a + 3 * c * c

    return size, 3 * (3 if ticks else 1) * (6 if avg else 1)


def gradient(X, u, size, scale):
    # All six scalar readings at distance sqrt(3), before naming the donor.
    samples = []
    for t in ((3, 1), (0, 2), (-3, 1), (-3, -1), (0, -2), (3, -1)):
        v = X[G["add"](u, t)]
        samples.append((t, size(v)))
    z = sum(complex_at(t) * sqrt(n) for t, n in samples) / (9 * scale)
    return samples, z


def points(samples, axis):
    # Integer lower bound on the sign of the projection, up to positive units.
    from math import isqrt

    lower = 0
    for (a, b), n in samples:
        weight = a * axis[0] + 3 * b * axis[1]
        lower += weight * (isqrt(n * 10**16) + int(weight < 0))
    return lower > 0


def check():
    sink, links, hand, blank, rows = read()
    X, d, donors, launch = G["disk"](links)
    first(links, hand, launch, {}, blank)
    assert len(links) == 6426 and len(rows) == 14
    for q, inward in zip(G["DOSES"], (8, 10), strict=True):
        books = {}
        for dose, s, signed, drops in rows:
            if q != dose:
                continue
            b = dict(zip(links, signed, strict=True))
            audit(links, hand, sink, b, {s: q})
            books[s] = b
            if s == C:
                hit = first(links, hand, launch, b, drops)
                assert (
                    sum(
                        G["norm"](X[v]) < G["norm"](X[u])
                        for u, v in zip(launch, hit, strict=True)
                    )
                    == inward
                )
        assert sorted(books) == sorted([C, *donors])
        for ticks in (False, True):
            for avg in (False, True):
                entries = gradients(links, X, donors, books, q, ticks, avg)
                annuli = bands(entries)
                assert [n for n, *_ in annuli] == [42, 81, 81, 51]
                assert max(abs(z.real - 1) for _, _, m, r in annuli for z in (m, r)) < (
                    0.021 if q == 1024 else 0.01
                )
                rings = bands(entries, True)
                assert (
                    max(abs(z.real - 1) for _, _, m, r in rings for z in (m, r)) < 0.07
                )
                if not ticks and not avg:
                    for title, groups in [("bands", annuli), ("rings", rings)]:
                        print(
                            q,
                            title,
                            [
                                (round(m.real, 5), round(r.real, 5))
                                for _, _, m, r in groups
                            ],
                        )
                ratios = []
                for s, b in books.items():
                    Y, _ = G["chart"](links, s, 20)
                    inv = {p: u for u, p in Y.items()}
                    size, scale = magnitudes(links, Y, b, ticks, avg)
                    for x in Y.values():
                        k = G["norm"](x)
                        if 16 <= k < 121:
                            samples, z = gradient(inv, x, size, scale)
                            axis = (-x[0], -x[1])
                            assert points(samples, axis)
                            ratios.append(z / (q * PRED * complex_at(axis) / k**1.5))
                assert len(ratios) == 1785
                if avg and not ticks:
                    err = sorted(abs(abs(z) - 1) for z in ratios)
                    assert 0.04 < err[892] < 0.05 and 0.53 < err[-1] < 0.60
                    print(
                        "Relative length error, median and maximum",
                        round(err[892], 5),
                        round(err[-1], 5),
                    )
    paired()
    return True


PAIR_SHA = "d45b2658c7088be50d410b74fbd30f01304025f7f99a83450f2f90cfdd756a02"
SITES = [1122, 1037, 1136, 1348, 1465]


def pair_data():
    raw = decompress((HERE / "two_wells.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == PAIR_SHA
    sink, header, blank, rows = json.loads(raw)
    links = {u: [v, w, y] for u, v, w, y, h in header}
    hand = {u: h for u, v, w, y, h in header}
    hit = [first(links, hand, SITES, {}, blank)]
    books = []
    for (sources, values, drops), expected in zip(
        rows, [[732], [2124], [732, 2124]], strict=True
    ):
        assert sources == expected
        b = dict(zip(links, values, strict=True))
        audit(links, hand, sink, b, {s: 8192 for s in sources})
        hit.append(first(links, hand, SITES, b, drops))
        books.append(b)
    assert [v[0] for v in hit] == [1037, 1231, 1019, 1037]
    assert b[1122] != [0] * 6
    return links, books, hit


def paired():
    links, books, hit = pair_data()
    X, _, _, _ = G["disk"](links)
    inv = {x: u for u, x in X.items()}
    assert X[732] == (0, 6) and X[2124] == (0, -6)
    for ticks in (False, True):
        for avg in (False, True):
            for u, x in zip(SITES, (3, 4, 6, 9, 10), strict=True):
                assert X[u] == (2 * x, 0)
                results = []
                for j, b in enumerate(books):
                    samples, z = gradient(
                        inv, X[u], *magnitudes(links, X, b, ticks, avg)
                    )
                    assert points(samples, (2 if j == 2 and x < 5 else -2, 0))
                    results.append(z)
                if avg and not ticks:
                    denom = 8192 * PRED * 2 * x / (x * x + 27) ** 1.5
                    print(
                        x,
                        "separate and joint",
                        round((results[0] + results[1]).real / denom, 4),
                        round(results[2].real / denom, 4),
                    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
