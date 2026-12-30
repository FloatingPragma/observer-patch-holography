"""Read radar contacts and all paired payments from each continuing area-survey bank."""
from collections import Counter
from itertools import combinations
from math import prod
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SPEC = run_path(str(HERE.parent / "forecast.py"))
SITES = SPEC["SITES"]
LEAVES = (7, 33, 65)


def routes(panel, archive):
    tapes = [bytes.fromhex(word) for word in archive["books"]]
    start = [0] * len(SITES)
    funding = {(u, page) for u, page, n in archive["funding"] if n == 1}
    last = {}
    for end in archive["cuts"]:
        words = {u: tape[a:b] for u, tape, a, b in zip(SITES, tapes, start, end, strict=True)}
        u, = [h for h in SITES if words[h] and words[h][0] < 3]
        funding.remove((u, start[SITES.index(u)]))
        pages = dict.fromkeys(SITES, 0)
        route = [u]
        while True:
            door = words[u][pages[u]]
            assert 0 <= door < 3
            pages[u] += 1
            last[u] = door
            v = panel["doors"][str(u)][door]
            if v == panel["sink"]:
                break
            receipt = words[v][pages[v]]
            assert 3 <= receipt < 6 and panel["incoming"][str(v)][receipt-3] == u
            pages[v] += 1
            route.append(v)
            u = v
        assert pages == {h: len(word) for h, word in words.items()}
        yield route, (u, door), tuple(last.get(h) for h in SITES)
        start = end
    assert not funding and start == [len(tape) for tape in tapes]


def bond_mask(last, panel):
    targets = {u: panel["doors"][str(u)][d] for u,d in zip(SITES,last,strict=True)}
    assert all(not (targets[0] == u and targets[u] == 0) for u in LEAVES)
    return sum(1 << i for i,u in enumerate(LEAVES) if targets[0] == u or targets[u] == 0)


def measured_tables(data, panel, clock):
    arms, through, bonds = Counter(), Counter(), Counter()
    n = 0
    for route, mark, last in data:
        if clock is not None and mark != (33, clock):
            continue
        n += 1
        assert all((u == 0) != (v == 0) for u,v in zip(route, route[1:]))
        bonds[bond_mask(last,panel)] += 1
        for a,b,c in zip(route,route[1:],route[2:]):
            if a == c:
                arms[a,b] += 1
        for a,b,c,d,e in zip(route,route[1:],route[2:],route[3:],route[4:]):
            if a == e and a in LEAVES and c in LEAVES and a != c and b == d == 0:
                through[a,c] += 1
    return n, arms, through, bonds


def principal_minors(bonds):
    def p(mask):
        return Q(sum(n for k,n in bonds.items() if k & mask == mask), bonds.total())
    singles = [p(1 << i) for i in range(3)]
    pairs = [p((1 << i) + (1 << j)) for i,j in combinations(range(3), 2)]
    cov = [singles[i]*singles[j] - joint for (i,j),joint in
           zip(combinations(range(3), 2), pairs, strict=True)]
    assert min(cov) >= 0
    # For a real Gram, p(7) must be the central term plus or minus
    # twice the product of the three signed off-diagonal entries.
    center = prod(singles) - sum(x*y for x,y in zip(singles, reversed(cov), strict=True))
    difference = p(7) - center
    assert difference > 0
    return singles, pairs, p(7), difference**2 - 4*prod(cov)


def marked_mixture(data, opening, panel, weights):
    funding = Counter()
    censuses = {0: Counter(), 1: Counter()}
    for route, mark, closing in data:
        buyer = route[0]
        funding[opening, buyer] += 1
        if mark[0] == 33:
            censuses[mark[1]][buyer,bond_mask(closing,panel)] += 1
        opening = closing
    assert len(funding) == 54*4
    assert all(n == weights[SITES.index(u)] for (_,u),n in funding.items())
    assert censuses[0] == censuses[1]
    base, slope = Counter(), Counter()
    for (buyer, mask), total in censuses[0].items():
        i = SITES.index(buyer)
        count, remainder = divmod(total, weights[i])
        assert not remainder
        base[mask] += count
        slope[mask] += count*(-3,9,1,-7)[i]
    assert [base[m] for m in range(8)] == [0,4,8,6,4,4,6,4]
    assert [slope[m] for m in range(8)] == [0,4,-8,14,4,4,-18,0]
    # Marked normalization stays 36, so the determinant residual is a
    # polynomial of degree at most six. Seven exact evaluations prove equality.
    for t in (Q(0), Q(1,40), -Q(1,40), Q(1,20), -Q(1,20), Q(1,12), -Q(1,12)):
        counts = Counter({m: base[m]+t*slope[m] for m in range(8)})
        _, _, triple, residual = principal_minors(counts)
        assert triple == Q(1,9) and residual == 64*t**2*(1+t)**2/6561
    return base


def midpoint_geometry():
    # Check the squared-range/volume normalizations against the earlier
    # independent 18-grant work survey and its Cayley/Gram calculation.
    work = run_path(str(SPEC["REC"] / "work_area/read.py"))
    r2, chord2, v2 = Q(5,9), Q(2,3), Q(1,324)
    edges = {(i,j): (r2 if i==0 else chord2) for i,j in combinations(range(4),2)}
    a2, work_v2 = work["tetrahedron"](edges, (0,1))
    assert work_v2 == v2 and a2 == Q(5,216)
    assert chord2 / (4*r2) == Q(3,10)
    # For x=A² and equal *proper* radial ranges r, a prescribed nonzero
    # tetrahedron volume allows x² - (r⁴/4)x + (9r²V²/16) <= 0.
    linear = r2**2 / 4
    constant = 9*r2*v2 / 16
    assert linear == Q(50,648)
    assert constant == Q(25**2 - 4*55, 648**2)
    assert a2*a2 - linear*a2 + constant < 0


def survey():
    rec = SPEC["REC"]
    panel = SPEC["R"]["load"](rec.parents[2]/"books.json.gz")["2026/1"]
    assert all({v for v in panel["doors"][str(u)] if v != panel["sink"]} == {0} for u in LEAVES)
    assert set(panel["doors"]["0"]) == set(LEAVES)
    warm = len(SPEC["F"]["LAB"]["WARM"])
    # Limb order is 7,33,65. These are returns in one uninterrupted paid flight.
    expected = {
        "plus":  [(1728, (75,99,123), (102,54,6), (34,18,2)),
                  (288, (14,5,59), (0,54,0), (0,18,0)), (288, (5,0,32), (0,0,0), (0,0,0))],
        "minus": [(2160, (195,171,147), (6,54,102), (2,18,34)),
                  (360, (22,13,67), (0,54,0), (0,18,0)), (360, (13,0,40), (0,0,0), (0,0,0))],
    }
    for name in ("plus", "minus"):
        book = json.loads(gzip.decompress((HERE.parent / f"{name}-books.json.gz").read_bytes()))
        all_routes = list(routes(panel, book))
        data = all_routes[warm:]
        weights = SPEC["DRIVES"][name]
        reference = marked_mixture(data,all_routes[warm-1][2],panel,weights)
        distribution = Counter(last for _,_,last in data)
        assert len(distribution) == 54 and set(distribution.values()) == {len(data)//54}
        for k, clock in enumerate((None, 0, 1)):
            n, arms, through, bonds = measured_tables(data, panel, clock)
            finger = (n, tuple(arms[0,u] for u in LEAVES), tuple(arms[u,0] for u in LEAVES),
                      tuple(through[a,b] for a,b in zip(LEAVES, LEAVES[1:]+LEAVES[:1])))
            assert finger == expected[name][k]
            assert sum(finger[-1]) == through.total()
            singles, pairs, triple, residual = principal_minors(bonds)
            assert triple == Q(1,9)
            if clock is None:
                assert singles == [Q(5,9)]*3 and pairs == [Q(7,27)]*3 and residual == 0
                assert triple / 36 == Q(1,324)
            else:
                assert residual == {"plus": Q(1,5184), "minus": Q(4,50625)}[name]
            print(name, clock, finger, "three-bond frequency", triple, "minor residual", residual)
    # Independent balanced calendar. Both marked doors actually give all
    # seven minors of a positive matrix here; the changed drives fail.
    balanced = SPEC["REC"] / "clocked_sky/continuous/books.json.gz"
    old = list(routes(panel, json.loads(gzip.decompress(balanced.read_bytes()))))[warm:warm+864]
    for side in (0,1):
        n, _, _, counts = measured_tables(old,panel,side)
        assert n==144 and counts==Counter({m: 4*c for m,c in reference.items()})
        singles,pairs,triple,residual = principal_minors(counts)
        assert (singles,pairs,triple,residual) == (
            [Q(1,2),Q(2,3),Q(1,2)], [Q(5,18),Q(2,9),Q(5,18)], Q(1,9), 0)
    midpoint_geometry()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    survey()
