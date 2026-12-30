"""Check the return hypothesis against reciprocal purchases on a complete sphere."""

from fractions import Fraction
from hashlib import sha256
import json
import lzma
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WIRE = HERE.parents[6] / "flight_clocks/contact_clocks/widths/wire"
FLIGHT = run_path(str(WIRE / "flight.py"))
CLOCK = FLIGHT["clock"]
CASES = [(10001, 3, False)] + [(31000, n, p) for n in (3, 4, 6) for p in (False, True)]
DOSES = (96, 192)
BOOKS = HERE / "loops.json.xz"


def openings():
    for held in (False, True):
        for case, sites in CLOCK["records"](held):
            if case in CASES:
                assert set(sites) == set(range(38))
                yield case, sites


EDGE = FLIGHT["edge"]
FIRST = (0, 3, 12, 15, 10, 1, 2, 7, 8, 5, 0)
EIGHT = (1, 2, 7, 8, 5, 16, 19, 10, 1)
TWELVE = (7, 8, 25, 26, 17, 18, 31, 28, 15, 12, 23, 20, 7)
UNIT = 10**12


def pairs(sites, edges):
    """Match two different immediate return paths between the very same tickets."""
    adj = FLIGHT["tickets"]["network"](sites)
    after = {x: [y for y, _, sign in arcs if sign == 1] for x, arcs in adj.items()}
    joined = set()
    for x, launches in after.items():
        by_exit = {}
        for y in launches:
            for z in after[y]:
                if z[:2] == y[:2][::-1]:
                    for w in after[z]:
                        by_exit.setdefault(w, set()).add(EDGE(*y[:2]))
        for legs in by_exit.values():
            joined.update((a, b) for a in legs for b in legs if a < b)
    family = {e: e for e in edges}
    for a, b in joined:
        family = {e: family[a] if group == family[b] else group for e, group in family.items()}
    assert len(set(family.values())) == 1
    return len(joined)


def purchases():
    raw = lzma.decompress(BOOKS.read_bytes())
    assert sha256(raw).hexdigest() == "70d1f8064089283beeb635aaf3b263e7221149a1c415ce770d07db67ca40c984"
    data = json.loads(raw)
    assert [(tuple(c), q) for c, q, _ in data] == [(c, q) for c in CASES for q in DOSES]
    return {(tuple(c), q): rows for c, q, rows in data}


def next_slots(sites):
    slots = []
    for h in range(38):
        issues = [w % 8 for w in bytes.fromhex(sites[h][2]) if w % 8 < 3]
        assert issues and all(y == (x + 1) % 3 for x, y in zip(issues, issues[1:]))
        slots.append((issues[-1] + 1) % 3)
    return slots


def counts(sites, rows, q):
    """Check all internal receipts, including their marks, and each working balance."""
    assert len(rows) == 38
    ready = next_slots(sites)
    result = []
    for source, words in enumerate(rows):
        assert len(words) == 38
        sent, received, issues = {}, {}, []
        for h, data in enumerate(words):
            near, priority, _ = sites[h]
            tape = bytes.fromhex(data)
            n = 0
            for w in tape:
                slot = w % 8
                if slot < 3:
                    assert slot == (ready[h] + n) % 3
                    n += 1
                    if near[slot] in sites:
                        sent.setdefault((h, near[slot]), bytearray()).append(w >> 3)
                else:
                    assert slot < 6
                    payer = priority[slot - 3]
                    assert payer in sites
                    received.setdefault((payer, h), bytearray()).append(w >> 3)
            assert n == len(tape) - n + q * (source == h)
            issues.append(n)
        assert sent == received
        result.append(issues)
    return result


def prices(d, edges, q):
    work = {(u, v): Fraction(d[u][u] + d[v][v] - d[u][v] - d[v][u], 3 * q)
            for u, v in edges}
    assert min(work.values()) > 0
    return work


def sides(ring, values):
    assert ring[0] == ring[-1] and len(ring) % 2 == 1
    w = [values[EDGE(x, y)] for x, y in zip(ring, ring[1:])]
    return sorted(w[::2]), sorted(w[1::2])


def dominates(ring, values):
    a, b = sides(ring, values)
    return a != b and (all(x <= y for x, y in zip(a, b)) or all(x >= y for x, y in zip(a, b)))


def floor_root(value):
    return isqrt(value.numerator * UNIT**2 // value.denominator)


def disagreement(ring, work):
    """Exact zero by cancellation or a signed difference certified away from zero."""
    a, b = sides(ring, work)
    if a == b:
        return 0
    gap = sum(map(floor_root, a)) - sum(map(floor_root, b))
    assert abs(gap) > len(a)
    return gap


def circuits(parent, edges):
    def path(v):
        result = []
        while v is not None:
            result.append(v)
            v = parent[v]
        return result

    rings = {}
    for u, v in sorted(edges):
        if parent[u] == v or parent[v] == u:
            continue
        a, b = path(u), path(v)
        while a and b and a[-1] == b[-1]:
            common = a.pop()
            b.pop()
        rings[u, v] = a + [common] + b[::-1] + [u]
    assert len(rings) == 17
    return rings


def error_bound(parent, work):
    """Primal endpoint potentials and a dual ring for the uniform error."""
    colour = {0: 1}
    for v, u in parent.items():
        if u is not None:
            colour[v] = -colour[u]
    arcs = []
    for (x, y), w in sorted(work.items()):
        assert colour[x] == -colour[y]
        u, v = (x, y) if colour[x] == 1 else (y, x)
        length = floor_root(w)
        arcs.extend(((v, u, length), (u, v, -length)))

    def solve(epsilon):
        dist = dict.fromkeys(parent, 0)
        prev = {}
        for _ in parent:
            changed = None
            for u, v, weight in arcs:
                proposal = dist[u] + weight + epsilon
                if dist[v] > proposal:
                    dist[v], prev[v], changed = proposal, u, v
            if changed is None:
                return dist, None
        for _ in parent:
            changed = prev[changed]
        witness = [changed]
        while prev[witness[-1]] != changed:
            witness.append(prev[witness[-1]])
        return None, witness + [changed]

    lo, hi = -1, max(w for _, _, w in arcs)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if solve(mid)[0] is None:
            lo = mid
        else:
            hi = mid
    fit, _ = solve(hi)
    assert all(abs(colour[u] * fit[u] + colour[v] * fit[v] - floor_root(w)) <= hi
               for (u, v), w in work.items())
    if not hi:
        return 0
    _, witness = solve(lo)
    assert abs(disagreement(witness, work)) > lo * (len(witness) - 1)
    return hi


def evaluate(parent, edges, work):
    rings = circuits(parent, edges)
    gap = {e: disagreement(p, work) for e, p in rings.items()}
    legs = {e: floor_root(w) for e, w in work.items()}
    tree = {e: legs[e] for e in edges - rings.keys()}
    forecast = FLIGHT["infer"](parent, edges, tree)
    assert all(forecast[e] - legs[e] == gap.get(e, 0) for e in edges)
    return sum(bool(d) for d in gap.values()), disagreement(FIRST, work), error_bound(parent, work)


def check():
    data = purchases()
    rows = []
    for case, sites in openings():
        parent, edges = FLIGHT["survey"](sites)
        assert pairs(sites, edges) == (101 if case == CASES[0] else 102)
        assert evaluate(parent, edges, dict.fromkeys(edges, Fraction(1))) == (0, 0, 0)
        results = []
        for q in DOSES:
            work = prices(counts(sites, data[case, q], q), edges, q)
            assert dominates(EIGHT, work)
            results.append(evaluate(parent, edges, work))
        expected = {
            (10001, 3): [(17, 12944614000, 3245703724), (17, -6456429656, 1715192039)],
            (31000, 3): [(16, -12950374832, 3241059820), (16, 1077987083, 1806368922)],
            (31000, 4): [(17, 19399545458, 3105072295), (17, -1072226251, 1804904279)],
        }
        expected[31000, 6] = expected[31000, 3]
        assert results == expected[case[:2]]
        rows.append((case, results))
    assert [case for case, _ in rows] == CASES
    for case, row in rows:
        print(case, row)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
