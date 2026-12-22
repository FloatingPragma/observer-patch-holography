"""Read an identified payment round trip on unused upper load comparisons."""

from collections import Counter
from hashlib import sha256
import gzip
import json
from math import comb

from flint import arb, ctx

from . import flight_legs, order_clock, timed_pair

HIDDEN = {2, 3, 4}
SIM = timed_pair.GRAPH


def alphabet():
    assert sum(timed_pair.SLOTS.values()) == 1200
    possible = {i: set() for i in range(20)}
    settings = Counter()
    for op, w in timed_pair.SLOTS.items():
        if op.kind == "load":
            i, j = SIM.actors(op)
            assert w == 13
            settings[i, j, op.choice] += 1
            possible[i].add(j)
            possible[j].add(i)
    assert len(settings) == 60
    assert all(settings[i, j, bit] == 1 for i, j, _ in list(settings) for bit in (0, 1))
    distances = {}
    for i in possible:
        layer = {i}
        done = set()
        depth = 0
        while layer:
            for x in layer:
                distances[i, x] = depth
            done.update(layer)
            layer = {j for x in layer for j in possible[x]} - done
            depth += 1
        assert len(done) == 20
    partners = {i: sorted(q - HIDDEN) for i, q in possible.items() if i not in HIDDEN}
    assert min(map(len, partners.values())) >= 2
    return partners, distances


def select(rows, distances):
    # Use transfer ranks at each sender. Disjoint comparisons need no order.
    rank = Counter()
    departure = {}
    candidates = []
    for path in flight_legs.chains(rows, SIM):
        i, j, key, _ = path[-1]
        rank[i] += 1
        departure[key] = rank[i]
        if j in HIDDEN:
            continue
        earlier = [x for x, p in enumerate(path[:-1]) if p[0] == j]
        if not earlier:
            continue
        loop = path[earlier[-1] :]
        vertices = tuple(e[0] for e in loop)
        if HIDDEN.intersection(vertices):
            continue
        if any(marks[a][3] != 1 or marks[b][3] != 0 for a, b, _, marks in loop):
            continue
        start = loop[0]
        if path[-1][3][j][2] != start[3][j][2] + 1:
            continue
        for left, right in zip(loop, loop[1:]):
            relay = left[1]
            assert relay == right[0] and left[3][relay][2] + 1 == right[3][relay][2]
        distance = max(distances[j, x] for x in vertices)
        candidates.append(
            ((-distance, -len(vertices), vertices, departure[start[2]]), loop)
        )
    if not candidates:
        return None
    return min(candidates, key=lambda r: r[0])


def ticks(rows, home, partner, start, end):
    counts = [0, 0, 0, 0]
    for k, i, c, mask, *_ in rows[start + 1 : end]:
        if order_clock.flight.KINDS[k] != "load":
            continue
        pair = tuple(map(int, SIM.mesh.pair[i]))
        if set(pair) != {home, partner}:
            continue
        counts[2 * c] += 1
        counts[2 * c + 1] += (mask >> pair.index(home)) & 1
    return counts


def panel(rows, partners, distances):
    chosen = select(rows, distances)
    if chosen is None:
        return None
    (dist, _, path, rank), loop = chosen
    a = path[0]
    p = partners[a][0]
    ends = ticks(rows, a, p, loop[0][2], loop[-1][2])
    holds = [0] * 4
    for first, last in zip(loop, loop[1:]):
        x = first[1]
        b = next(y for y in partners[x] if {x, y} != {a, p})
        for i, v in enumerate(ticks(rows, x, b, first[2], last[2])):
            holds[i] += v
    return dict(distance=-dist, route=path + (a,), rank=rank, away=ends, holding=holds)


def tail(n, k, p):
    # Inclusive equal tails, with both ends counted on a tie.
    left = arb(0)
    right = arb(0)
    for j in range(n + 1):
        t = arb(comb(n, j)) * p**j * (1 - p) ** (n - j)
        if j <= k:
            left += t
        if j >= k:
            right += t
    return left, right


def probability(n, k, p):
    return min(1.0, *(2 * float(x) for x in tail(n, k, p)))


def interval(a, b, z):
    """Invert each one-sided test at 0.025. Round the gain bounds out."""
    assert a > 0 and b > 0
    bounds = []
    for ix in (1, 0):

        def below(k):
            p = arb(k) / (k + 1000 * z)
            t = tail(a + b, a, p)[ix] * 40
            assert t < 1 or t > 1
            return (t < 1) if ix == 1 else (t > 1)

        lo, hi = 0, 1000
        while below(hi):
            hi *= 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if below(mid):
                lo = mid
            else:
                hi = mid
        bounds.append((lo if ix == 1 else hi) / 1000)
    return bounds


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    body = gzip.decompress(order_clock.ARCHIVE.read_bytes())
    assert sha256(body).hexdigest() == order_clock.DIGEST
    par, dist = alphabet()
    cases = json.loads(body)
    test = [panel(rows, par, dist) for rows in cases]
    used = [p for p in test if p]
    scores = []
    with ctx.workprec(128):
        z = (-arb(1) / 32).exp()
        for i in range(4):
            a, b = [sum(row[k][i] for row in used) for k in ("away", "holding")]
            ratio = z if i % 2 else arb(1)
            share = 1 / (1 + ratio)
            scores.append(
                dict(
                    local=a,
                    relay=b,
                    predicted=float((a + b) * share),
                    gap=float(a - b / ratio),
                    p=probability(a + b, a, share),
                    gain95=interval(a, b, ratio),
                    double_p=probability(a + b, a, 2 / (2 + ratio)),
                )
            )
        a = scores[1]["local"] + scores[3]["local"]
        b = scores[3]["relay"]
        control = dict(
            local=a,
            relay=b,
            gain95=interval(a, b, z),
            equal_p=probability(a + b, a, 1 / (1 + z)),
            double_p=probability(a + b, a, 2 / (2 + z)),
        )
    return dict(
        selected=len(used),
        distance=max(r["distance"] for r in used),
        transfers=sum(len(r["route"]) - 1 for r in used),
        control=control,
        scores=scores,
        rows=test,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
