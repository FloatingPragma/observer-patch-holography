"""An exact obstruction to clocks that sum fixed prices for signed entries."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "order.py"))
P, A = LAB["P"], LAB["A"]
SIX = {"A/12-25": 36, "A/25-27": 36, "A/31-31": 35, "A/46-71": 36,
       "B/27-31-50": 34, "B/31-46-50": 34}
# One weight per (home, receipt flag, peer). Unlisted weights vanish.
NEAR = {(106, 1, 77): 560739480, (190, 1, 227): 29528069, (227, 1, 276): 327524481873,
        (231, 1, 184): 121212905615, (38, 1, 61): 79782295808, (42, 1, 25): 14702714,
        (46, 1, 31): 2555201049}
# Each row omits one of the six ratio constraints, in order.
TYPES = [(106, 1, 77), (223, 1, 176), (31, 1, 50), (42, 1, 67), (44, 0, 67),
         (65, 1, 42), (50, 0, 31), (16, 1, 29), (67, 1, 44), (46, 1, 31)]
RELAXED = [
    (840, 6272, 618, 309, 639, 3471, 0, 0, 0, 0),
    (24, 220, 6, 3, 129, 3, 0, 0, 0, 0),
    (0, 588, 14, 9, 387, 9, 4, 0, 0, 0),
    (0, 2931, 140, 0, 0, 1800, 40, 756, 90, 0),
    (0, 159, 0, 0, 50, 20, 0, 14, 0, 20),
    (0, 159, 0, 0, 30, 20, 0, 34, 0, 20),
]
GATES = {(16, 0, 7, 1), (209, 0, 166, 1), (40, 1, 23, 0), (176, 0, 221, 1),
         (114, 0, 83, 1), (221, 1, 270, 0), (1, 1, 2, 0)}

def matched():
    rows, *_ = A["archive"]()
    for menu in ("A", "peer", "B"):
        arm = "B" if menu == "B" else "A"
        for tag, control, after in P["purchases"](menu):
            forecast = P["forecast"](control)
            if forecast is None:
                continue
            data = A["panel"](rows, arm+"/0/02/"+tag, after)
            yield menu+"/"+tag, data, forecast[2], rows[A["LAB"]["LAB"]["SOURCE"][arm]]


def cone(pred, x):
    return A["LAB"]["TEST"]["R"]["reached"](pred, x) | {x}


def reports(data, source):
    w, pred, _, _ = data

    def start(u):
        return source["start"][str(u)][0]

    def receipt(u, j):
        assert j > start(u)
        return [i for i, (inc, _) in enumerate(w[u]) if inc][j-start(u)-1]

    def latest(u, j, v):
        seen = cone(pred, (u, receipt(u, j)))
        count = sum(w[v][i][0] for h, i in seen if h == v)
        assert count > 0
        return start(v)+count

    return latest(75, 90, 112), latest(112, 33, 75), w[75][receipt(75, 91)][1]


def certificate(rows):
    """Integer checks for every signed type, including every zero coefficient."""
    assert rows.keys() == SIX.keys()
    keys = set().union(*(set(long) for _, long in rows.values()))
    assert len(keys) == 952
    simple = (1, -1, 1, -1, -3, 3)
    lower = (5914865, -5914865, 6233236, -6140908, -20443993, 20443993)
    positive = 0
    for k in keys:
        early = [rows[tag][0][k] for tag in SIX]
        delta = [8*rows[tag][1][k]-n*rows[tag][0][k] for tag, n in SIX.items()]
        cost = sum(x*y for x, y in zip(simple, delta, strict=True))
        assert 2*cost >= early[2]
        positive += cost > 0
        left = sum(x*y for x, y in zip(lower, delta, strict=True))
        right = sum(abs(x)*y for x, y in zip(lower, early, strict=True))
        assert 1000000*left >= 8*7005*right + int(right > 0)
    assert positive == 686
    for j, (tag, n) in enumerate(SIX.items()):
        short, long = rows[tag]

        def error(weights):
            e = sum(short[k]*v for k, v in weights.items())
            t = sum(long[k]*v for k, v in weights.items())
            assert e > 0
            return abs(8*t-n*e), e

        numerator, e = error(NEAR)
        assert 1000000*numerator < 8*7006*e
        for i, row in enumerate(RELAXED):
            value, _ = error(dict(zip(TYPES, row, strict=True)))
            assert (value != 0) == (i == j)


def height(pred, order, omit):
    result = {}
    for y in order:
        if y[0] not in omit:
            result[y] = max((result[x]+(x[0] != y[0]) for x in pred[y] if x[0] not in omit),
                            default=0)
    return result


def reset_span(pred, seq, start, end, omit):
    """Begin a new chain at the first event of the interval."""
    hops = {start: 0}
    for y in seq[seq.index(start)+1:]:
        if y[0] in omit:
            continue
        value = max((hops[x]+(x[0] != y[0]) for x in pred[y] if x in hops), default=-1)
        if value >= 0:
            hops[y] = value
        if y == end:
            break
    return hops[end]


def compare(key, data, n, rows):
    w, pred, rc, edges = data
    a, b, c = [rc[54, i] for i in (55, 63, 79)]
    d, e = rc[81, 34], rc[81, 51]
    assert (a, d) in edges and (c, e) in edges
    p, q = [next(x for x, y in edges if y == t and x[0] == 112) for t in (d, e)]
    assert (p, q) == (rc[112, 22], rc[112, 37])
    assert P["payers"](w, p) == P["payers"](w, q) == (149,)
    assert P["payers"](w, d) == P["payers"](w, e) == (54, 112)
    seq, _ = LAB["ancestry"](pred)
    h = height(pred, seq, set())
    left = height(pred, seq, {81, 112})
    right = height(pred, seq, {54, 75})
    assert h[a] == left[a] == h[p] == right[p] == 41
    assert h[b] == left[b] == 57
    assert h[c] == left[c] == h[q] == right[q] == 41+2*n
    assert h[d] == h[a]+1 and h[e] == h[c]+1
    assert all(h[y]-h[x] == 1 for x, y in A["past"](data, (54, 79))
               if {81, 112}.isdisjoint((x[0], y[0])))

    for first, last, steps in ((a, b, 16), (a, c, 2*n), (b, c, 2*n-16),
                               (p, q, 2*n), (d, e, 2*n)):
        assert reset_span(pred, seq, first, last, set()) == steps
        omit = {81, 112} if first[0] == 54 else {54, 75}
        loss = 2 if first == a else 0
        assert reset_span(pred, seq, first, last, omit) == steps-loss

    before, mid, last = (cone(pred, t) for t in (a, b, c))
    assert before < mid < last
    if key in SIX:
        assert n == SIX[key]
        fixed, residual, _, _ = LAB["timing"](data, n)
        assert fixed(residual)
        rows[key] = tuple(Counter((u, *w[u][i]) for u, i in past-before)
                          for past in (mid, last))

    def count(events):
        return sum((u, *w[u][i], w[u][i-1][0] if i else 0) in GATES for u, i in events)

    assert count(before) == count(cone(pred, d))
    assert count(last) == count(cone(pred, e))
    short, long = count(mid-before), count(last-before)
    if key in SIX:
        assert (short, long) == (8, n)
    return short > 0 and 8*long == n*short


def equations(data, held, full=True):
    w, _, _, edges = data
    adjusted = {(x, y): (x[0], *P["payers"](w, x)) for x, y in edges} if full else None
    return A["HAND"]["forest"](w, sorted(edges-held), types=adjusted, handling=False)


def combine(basis, other):
    for row in other.values():
        A["reduce"](row, basis, True)


def offset(data, last):
    """One exact change of the common mismatch in every original purchase."""
    _, _, rc, edges = data
    region = {233: (2, 3, 5, 6, 7), 186: (13, 14), 145: (19,), 149: (20,),
              112: (37,), 280: (2, 4, 5), 284: (2, 3, 4), 237: (4,)}
    moved = {rc[u, i] for u, stops in region.items() for i in stops}
    assert len(moved) == 17 and last[0] in moved and last[1] not in moved
    assert moved.isdisjoint({rc[112, 22], rc[54, 55], rc[54, 63], rc[54, 79]})
    change = {(186, 233): 1, (280, 231): -1}
    counts = Counter()
    for x, y in edges-{last}:
        step = int(y in moved)-int(x in moved)
        assert step == change.get((x[0], y[0]), 0)
        counts[step] += 1
    assert counts[1] == 4 and counts[-1] == 2


def withhold(data, n, pooled):
    """Use every first-service equation except the second delivery from 112."""
    w, _, rc, edges = data
    last = rc[112, 37], rc[81, 51]
    assert last in edges
    offset(data, last)
    add = A["add"]
    for full in (False, True):
        path, root, basis = equations(data, {last}, full)
        assert len({root[rc[v]] for v in [(112, 37), (112, 22), (54, 79), (54, 55), (54, 63)]}) == 1
        left = add(path[rc[54, 79]], path[rc[54, 55]], -1)
        early = add(path[rc[54, 63]], path[rc[54, 55]], -1)
        right = add(path[rc[112, 37]], path[rc[112, 22]], -1)
        gap = add(right, left, -1)
        assert A["reduce"](gap, basis)
    combine(pooled, basis)
    return early, left, gap, n


def bridge(pooled, spans):
    e, _, g, _ = spans[0]
    add = A["add"]
    assert A["reduce"](g, pooled)
    for early, left, gap, n in spans:
        assert not A["reduce"](add(early, e, -1), pooled)
        assert not A["reduce"](add(left, early, -n, 8), pooled)
        assert not A["reduce"](add(gap, g, -1), pooled)
    return g


def calibrate(pooled, gap):
    """Test different funding, withholding the calibrator's own last match first."""
    rows, records, *_ = A["archive"]()
    pre = P["READER"]["archive"]()
    for arm, tag, pay in (("A", "0-12", (108, 112)), ("A", "0-14", (108, 112)),
                          ("B", "12-50", (108, 112)), ("A", "0-25", (112,)),
                          ("A", "31-50", (112,))):
        key = arm+"/0/02/"+tag
        data = A["panel"](rows, key, pre[tag][1] if arm == "A" else records[key])
        A["possible"](data)
        end = 50 if tag == "31-50" else 52
        assert P["LAB"]["outcome"](data) == (end, pay)
        rc = data[2]
        link = rc[112, 37], rc[81, end]
        assert link in data[3]
        for held in ({link}, set()):
            eq = dict(pooled)
            _, _, aux = equations(data, held)
            combine(eq, aux)
            free = bool(A["reduce"](gap, eq))
            assert free == (bool(held) or tag == "0-25")


def run():
    score, transfers, rows = Counter(), Counter(), {}
    local = Counter()
    pooled, spans = {}, []
    for key, data, n, source in matched():
        A["possible"](data)
        spans.append(withhold(data, n, pooled))
        menu, tag = key.split("/")
        transfers[menu, compare(key, data, n, rows)] += 1
        if menu == "B":
            continue
        own, mark, payer = reports(data, source)
        local[own, payer] += 1
        score[mark, payer, n] += 1
        if tag == "12-25":
            assert (mark, payer, n) == (83, 54, 36)
            assert P["peer"](data)[:2] == ((8, 36), (8, 36))
    assert local == {(36, 54): 17, (35, 54): 9, (36, 48): 3, (35, 48): 2}
    assert score == {(83, 54, 36): 9, (81, 54, 36): 9, (83, 54, 35): 6,
                     (83, 48, 35): 5, (81, 54, 35): 2}
    assert transfers == {("A", True): 11, ("A", False): 9, ("peer", True): 4,
                         ("peer", False): 7, ("B", True): 6, ("B", False): 11}
    certificate(rows)
    calibrate(pooled, bridge(pooled, spans))
    print("Payer 16/31 against constant 26. Directed ratio 20/31 against constant 18.")
    print("Six constraints. Additive error between 0.007005 and 0.007006.")
    print("One previous sign 21/48. Longest payment paths 48/48.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
