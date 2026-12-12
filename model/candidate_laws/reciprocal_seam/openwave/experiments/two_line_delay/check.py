"""Independent audit of the net routes, all pulses, fringe sizes and modular table."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def loaded(name, digest):
    raw = (HERE / name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def modular():
    # Recurrences for T_(2m-1)(2/3), T_m(11/18).
    candidates = set(product((1, -1), (1, -1), range(84)))
    rows = {}
    for q, period in ((49, 21), (11, 12), (13, 7)):
        a = 2 * pow(3, -1, q) % q
        b = 11 * pow(18, -1, q) % q
        initial = a, a, 1, b
        x, y, u, v = initial
        matches = []
        for m in range(period):
            for s, t in product((1, -1), repeat=2):
                if (7 * s * x - 6 * t * u - 1) % q == 0:
                    matches.append((s, t, m))
            x, y, u, v = y, ((4 * a * a - 2) * y - x) % q, v, (2 * b * v - u) % q
        assert initial == (x, y, u, v)
        candidates = {
            (s, t, i) for s, t, i in candidates if (s, t, i % period) in matches
        }
        rows[q] = matches
    assert {(s, t, j % 21) for s, t, j in candidates} == {(1, 1, 1)}
    return rows


def charts(p, ctl):
    edges = p["edges"]
    near = {a: set() for a in sum(edges, [])}
    for a, b in edges:
        near[a].add(b)
        near[b].add(a)

    def grow(nodes):
        return nodes.union(*(near[a] for a in nodes))

    path = p["path"]
    assert all(b in near[a] for a, b in zip(path, path[1:]))
    assert path[0] == edges[13][0] and path[-1] == edges[32][0]
    reached = {path[0]}
    for _ in range(16):
        assert path[-1] not in reached
        reached = grow(reached)
    assert path[-1] in reached
    rims = []
    for face in p["faces"]:
        assert len(face) == len(set(face)) == 6
        rims.append(
            [
                (edges.index(sorted((a, b))), 1 if a < b else -1)
                for a, b in zip(face, face[1:] + face[:1])
            ]
        )
    assert all(sum(e in dict(r) for r in rims) <= 2 for e in range(len(edges)))
    isolated = set(dict(rims[2]))
    other = set(e for i, r in enumerate(rims) if i != 2 for e, _ in r)
    assert {13, 14} <= isolated and {32, 91} <= other and not isolated & other
    reachable = {11}
    for _ in range(8):
        assert 32 not in reachable
        reachable = reachable.union(
            *(set(dict(r)) for r in rims if reachable.intersection(dict(r)))
        )
    assert 32 in reachable
    active = set(a for e in other for a in edges[e])
    reached = set(edges[14])
    assert not active & grow(reached) and active & grow(grow(reached))
    for k, case in enumerate(p["cases"]):
        left, right = edges[case["source"]]
        # Follow each initial owner, cancelling every spectator contribution.
        targets = [{2: 1}, {3: 1, 5: -1, 8: -1, 13: 1}][k]
        current = {}
        for i, t in targets.items():
            for e, s in rims[i]:
                current[e] = current.get(e, 0) + s * t
        assert {e: 3 * q for e, q in current.items() if q} == dict(ctl["circuits"][k])
        assert [sum(current.get(e, 0) * s for e, s in r) for r in rims] == [
            (6 + k) * targets.get(i, 0) for i in range(len(rims))
        ]
        permutation = {i: i for i in near}
        sums = {}
        for e in case["route"]:
            a, b = edges[e]
            for origin, sign in ((permutation[a], -1), (permutation[b], 1)):
                sums[origin, e] = sums.get((origin, e), 0) + sign
            permutation[a], permutation[b] = permutation[b], permutation[a]
        assert all(i == j for i, j in permutation.items())
        assert {i: v for i, v in sums.items() if v} == {
            (a, e): s * v
            for a, s in ((left, -1), (right, 1))
            for e, v in current.items()
            if v
        }
    return rims


def pulses(p, ctl, rims, w):
    assert w == F(1, 9)

    # For the chart with at most two rims per edge the squared frequency
    # is at most 12 by summing absolute entries of the face Gram matrix.
    def series(initial, n):
        start = [initial.get(j, 0) for j in range(len(p["edges"]))]
        prev, cur = start, start
        for i in range(n + 1):
            yield F(cur[13], 9**i), F(cur[32], 9**i)
            nxt = [18 * x - (9 if i == 0 else 81) * y for x, y in zip(cur, prev)]
            for rim in rims:
                turn = sum(cur[e] * s for e, s in rim)
                for e, s in rim:
                    nxt[e] -= s * turn
            prev, cur = cur, nxt

    for src in (14, 91):
        for i, row in enumerate(series({src: -3}, 24)):
            for d, k in zip(row, p["cases"], strict=True):
                sig = k["signals"]
                assert d == F(int(sig[str(src)][i]) - int(sig["ref"][i]), 9**i)
    assert ctl["route"] == [21, 19, 11]
    for n, run in enumerate(ctl["runs"][:4]):
        kicks = {14: 3}
        left, right = p["edges"][14]
        changes = {left: 3, right: -3}
        for edge in ctl["route"][:n]:
            a, b = p["edges"][edge]
            x, y = changes.get(a, 0), changes.get(b, 0)
            changes[a], changes[b] = y, x
            kicks[edge] = y - x
        for i, (row, observed) in enumerate(
            zip(series(kicks, 60), run["records"], strict=True)
        ):
            assert row == tuple(map(F, observed))
            if n == 3 and i >= 8:
                error = 6 * 6 * ((2 * i + 1) ** 2 + 2) * F(17, 10**12) / 2
                for threshold in (F(1, 1000), F(1, 10)):
                    assert abs(abs(row[1]) - threshold) > error
                if i == 8:
                    assert row[1] > error


def fringe_law(p, ctl):
    with localcontext() as ctx:
        ctx.prec = 54
        for k in (0, 1):
            for h, data in (
                (Decimal(1) / 3, p["cases"][k]["fringes"]),
                (Decimal(2) / 5, ctl["probes"][k]["changed"]),
            ):
                a = 1 - (6 + k) * h * h / 2
                sine = (1 - a * a).sqrt()
                x, y = Decimal(1), a
                for vals in data:
                    for v, t in zip(vals, [1, Decimal(5 + k) / 4], strict=True):
                        pred = (-h * (6, 28)[k] * t * (1 - y) / (4 * sine)).exp()
                        assert abs(pred - Decimal(str(v))) < Decimal("3e-13")
                    x, y = y, 2 * a * y - x


def verify():
    p = loaded(
        "records.json",
        "1d341b14387cd9db415c0ccef0625de42f1374681c049753c280fcaf77f4ffcf",
    )
    c = loaded(
        "controls.json",
        "23b871c44b9f66f9405737541d15f01b2cfc8128e99e5a36dc6d5ef1ddd091ec",
    )
    rims = charts(p, c)
    pulses(p, c, rims, F(1, 9))
    fringe_law(p, c)
    return modular()


if __name__ == "__main__":
    print(verify())
