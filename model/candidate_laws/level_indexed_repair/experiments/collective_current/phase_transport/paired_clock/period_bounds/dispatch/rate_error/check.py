"""Sharp uniform-error thresholds on the 85 retained books, using rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).with_name("records.py")))
PAIR = ((-5, -3), (-4, -2))
TWO = ((-1, 1), (0, 1))
THREE = ((-1, 1), (0, 3), (-1, 2))
LATER = "6848763c621a21502ca2b542767df48e8f8e8e042f2a3c9fd6196628f2c5f7b2"
END = {19: (74, 74, 7, 6), 22: (75, 74, 9, 9), 28: (76, 74, 12, 13)}


def cycle(who, facts, readers, cap, twice):
    """Convex combinations on each arrow, balanced separately at every reader."""
    sites = [who.index(u) for u in readers]
    lo, hi, shift = 0, cap, 0
    for u, v in zip(sites, sites[1:]+sites[:1]):
        pairs = [(min(facts[v, j][u], cap), j) for j in range(1, cap+1) if facts[v, j][u]]
        gap = max(i-j for i, j in pairs)
        arrivals = [j for i, j in pairs if i-j == gap]
        # At source u the mean outgoing rank must exceed the preceding
        # edge's mean arrival by twice the candidate error.
        shift += twice-gap
        lo = max(lo, arrivals[0]-shift)
        hi = min(hi, arrivals[-1]-shift)
    assert shift == 0 and lo <= hi


def late(who, facts, mask):
    u, v = map(who.index, PAIR)
    a, b, x, y = END[mask]
    assert facts[v, b][u] >= a
    assert facts[u, y][v] >= x and facts[u, y+71][v] >= x+72
    # Equal steps force twice J above (a-b + x+72-y-71)/2 = 1.
    assert a-b+x+72-y-71 == 2
    weight = F(a+b-x-y, 143)
    assert 0 < weight < 1
    span = a-y-71*weight
    assert span == x+72*weight-b
    return span/2


def bounds(who, facts, cap, rates, error):
    """Maximize the required offset on every pair of readers."""
    den, num = error.denominator, error.numerator
    size = len(who)
    g = [rates.get(x, 1) for x in who]
    limits = [[None]*size for _ in who]
    for v in range(size):
        for j in range(1, cap+1):
            right = (den*j + num)*g[v]
            for u, i in enumerate(facts[v, j]):
                if u == v or not i:
                    continue
                value = (den*min(i, cap)-num)*g[u] - right
                old = limits[v][u]
                if old is None or value > old:
                    limits[v][u] = value
    return {(u, v): cost for v, row in enumerate(limits)
            for u, cost in enumerate(row) if cost is not None}


def offsets(edges):
    z = [0]*85
    for _ in z:
        changed = False
        for (u, v), cost in edges.items():
            if z[v] < z[u]+cost:
                z[v] = z[u]+cost
                changed = True
        if not changed:
            break
    return all(z[v] >= z[u]+cost for (u, v), cost in edges.items())


def check():
    out = {}
    unseen = A["read"](A["HERE"] / "later.json.gz", LATER)
    controls = {tuple(key): panel for key, panel in unseen}
    x, y = PAIR
    limit = F(145, 298)
    assert 2*149*limit == -3*75+5*74 == 71*75-70*74
    for key, books, ranks, sent in A["records"]():
        mask, desc = key
        who, facts = A["order"](books, ranks, sent)
        u, v = who.index(x), who.index(y)
        if not desc and mask == 19:
            assert facts[v, 74][u] >= 74 and facts[u, 77][v] >= 79
        if not desc and mask == 25:
            assert facts[v, 74][u] >= 75 and facts[u, 4][v] >= 4
        special = {(-5, -4), x}
        best = {u: 72 if u in special else 71 for u in who}
        common = {u: 75 if u in special else 74 for u in who}
        for n in (30, 84):
            if desc:
                cycle(who, facts, TWO, n, F(1))
                fixed = free = F(1, 2)
            elif n == 30 or mask == 25:
                cycle(who, facts, THREE, n, F(2, 3))
                fixed = free = F(1, 3)
            else:
                fixed = F(1, 2)
                free = late(who, facts, mask)
            assert offsets(bounds(who, facts, n, {}, fixed))
            if fixed != free:
                assert offsets(bounds(who, facts, n, best, free))
            out[mask, desc, n] = (fixed, free)
        # Check all earlier constraints too, with one offset per reader
        # per preparation covering both the original and withheld intervals.
        longer, marks = A["R"]["decode"](controls.pop(key))
        assert all(longer[t][:len(row)] == row for t, row in books.items())
        r, payments = A["L"]["LEDGER"](longer)
        A["C"]["reports"](longer, payments, [(y, x, marks)])
        keep, paths = A["order"](longer, r, payments)
        assert keep == who and all((i, 96) in paths for i in range(85))
        target = F(1, 2) if desc else limit
        assert offsets(bounds(keep, paths, 96, common, target))
        assert offsets(bounds(keep, paths, 96, {}, F(1, 2)))
        if not desc and mask in (19, 25):
            origin = F(3, 2) if mask == 19 else F(153, 2)
            assert origin + (75+74)*target == (74 if mask == 19 else 149)
            actual = marks[0][88:96]
            assert len(actual) == 8
            for j, value in enumerate(actual, 89):
                upper = (74*j + origin + 149*target)//75
                assert upper == j-int(mask == 19)
                assert value == paths[v, j][u] <= upper
            assert actual[-1] == 95
            assert any(t == j-int(mask == 19) for j, t in enumerate(actual, 89))
    assert len(out) == 16 and not controls
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for k, result in check().items():
        print(k, *result)
