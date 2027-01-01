"""Sharp exterior receipt bounds for the two releases at 27."""

from collections import defaultdict, deque
from hashlib import sha256
from itertools import permutations, combinations
from math import lcm
from pathlib import Path
from runpy import run_path

LOOPS = Path(__file__).resolve().parents[2] / "experiments/tidal_shape/loops"
H = run_path(str(LOOPS / "history.py"))
LOW = {
    0: (228, 230, 233, 234),
    5: (253, 255, 258, 259),
    14: (253, 254, 255, 256),
    31: (202, 204, 202, 205),
}
HIGH = {
    44: (149, 151, 151, 152),
    46: (186, 190, 188, 190),
    69: (109, 112, 111, 112),
    71: (134, 138, 135, 137),
    96: (105, 109, 106, 108),
}
B = ((27, 205), (27, 206))
A = ((27, 207), (27, 209))


def reached(g, key):
    todo = [key]
    seen = set()
    while todo:
        u = todo.pop()
        if u not in seen:
            seen.add(u)
            todo.extend(g[u])
    return seen


def read(panel):
    w, row = panel
    pred = H["graph"](w, row["sink"])
    succ = defaultdict(list)
    for e, prior in pred.items():
        for p in prior:
            succ[p].append(e)
    receipt = {}
    for v, word in w.items():
        if str(v) not in row["start"]:
            # A single receipt at a newly reached observer supplies no interval.
            assert v == 337 and word == ((1, 280),)
            continue
        credit = row["start"][str(v)][0]
        for i, (inc, _) in enumerate(word):
            credit += inc
            if inc:
                receipt[v, credit] = (v, i)
    assert len(w) == 241
    return w, pred, succ, receipt


def ranges(data, pair):
    w, pred, succ, receipt = data
    bounds = []
    for key in pair:
        for graph, select in ((pred, max), (succ, min)):
            hits = defaultdict(list)
            cone = reached(graph, receipt[key])
            for (v, credit), pos in receipt.items():
                if pos in cone:
                    hits[v].append(credit)
            bounds.append({v: select(values) for v, values in hits.items()})
    inner, outer = {}, {}
    for v in w.keys() - {pair[0][0]}:
        a, b, c, d = (row.get(v) for row in bounds)
        if b is not None and c is not None and b < c:
            inner[v] = (b, c)
        if a is not None and d is not None:
            outer[v] = (a, d)
    return inner, outer


def extend(data, dates):
    _, pred, _, receipt = data
    scale = lcm(*(x.denominator for x in dates.values()))
    physical = {receipt[key]: int(t * scale) for key, t in dates.items()}
    assert H["extend"](pred, physical, False) == len(pred)


def earlier_payer(data, pair, expected, choices):
    w, _, _, receipt = data
    dates = {}
    cost = 0
    twos = []
    for (v, credit), (_, i) in receipt.items():
        if v != 14:
            continue
        twice = w[v][max(0, i - 2) : i + 1] == ((1, 29), (0, 5), (1, 5))
        cost += 1 + twice
        if twice:
            twos.append(credit)
        dates[v, credit] = 8 * cost
    assert twos == expected
    for start, end in choices:
        extend(data, {**dates, pair[0]: start, pair[1]: end})


def both_readers(data, offset, count):
    """One strict clock at 5 and 14, plus two weak directions on the same events."""
    w, pred, _, receipt = data
    for mode in range(3):
        dates = {}
        total = {5: offset if mode == 0 else 0, 14: 0}
        for (v, _), key in receipt.items():
            if v not in total:
                continue
            i = key[1]
            suffix = w[v][max(0, i - 2) : i + 1]
            _, peer = suffix[-1]
            costs = (1, 0, 0)
            if v == 5 and peer == 14:
                costs = (65, 0, 2)
            if v == 14 and peer == 5:
                costs = (68, 0, 2)
                if suffix == ((1, 31), (0, 5), (1, 5)):
                    costs = (33, 1, 0)
                if suffix == ((1, 29), (0, 5), (1, 5)):
                    costs = (66, 0, 3)
            total[v] += costs[mode]
            dates[key] = total[v]
        assert len(dates) == count
        assert H["extend"](pred, dates, mode != 0) == len(pred)


def limit_clock(data, is_b):
    """A weak direction preserving the 2:1 contrast and attaining both limiting ratios."""
    w, pred, _, receipt = data
    later = {
        (-5, -31, 5): 5,
        (-5, 5, 29): 1,
        (31, -5, 5): 3,
        (29, -31, 5): 3,
        (31, -29, 5): 4,
        (-29, -5, 5): 4,
        (31, -31, 5): 4,
        (5, -5, 31): 1,
        (29, -5, 5): 6,
        (-5, -31, 31): 1,
        (-31, 5, 31): 1,
        (5, -29, 31): 2,
        (-29, -5, 29): 1,
        (29, -29, 5): 4,
    }
    totals = {5: 0, 14: 0}
    dates = {}
    for (v, _), key in receipt.items():
        if v not in totals:
            continue
        i = key[1]
        if v == 5:
            step = {14: 2, 12: 3}.get(w[v][i][1], 0)
        else:
            triple = tuple(p if inc else -p for inc, p in w[v][max(0, i - 2) : i + 1])
            assert all(triple)
            step = later.get(triple, 0)
        totals[v] += step
        dates[key] = totals[v]
    assert H["extend"](pred, dates, True) == len(pred)
    if is_b:

        def t(j):
            return dates[receipt[5, j]]

        assert (t(236) - t(228), t(253) - t(252), t(255) - t(253)) == (12, 2, 3)


def price_test(b, a):
    limit_clock(b, True)
    limit_clock(a, False)
    chain = ((5, 253), (14, 251), (14, 258), (5, 260))
    assert induced(a, chain) == set(combinations(chain, 2))

    def word(panel, c):
        end = panel[3][5, c][1] + 1
        return panel[0][5][end - 11 : end]

    assert [word(a, i) for i in range(254, 261)] == [
        word(b, i) for i in (253, 254, 255, 253, 254, 255, 253)
    ]


def induced(data, keys):
    _, pred, _, receipt = data
    ancestors = {k: reached(pred, receipt[k]) for k in keys}
    return {(a, b) for a, b in permutations(keys, 2) if receipt[a] in ancestors[b]}


def positive(x, y):
    """Sign of x + y sqrt(3), for integer x,y."""
    if y >= 0:
        return x > 0 or 3 * y * y > x * x
    return x > 0 and x * x > 3 * y * y


def threshold(data, omit=None):
    _, pred, _, receipt = data
    edges = {k: [] for k in pred}
    for k, parents in pred.items():
        for parent in parents:
            edges[parent].append((k, 0, 0))
    last = {}
    gaps = []
    for (v, _), key in receipt.items():
        if v not in (5, 44, 46) or v == omit:
            continue
        if v in last:
            p = last[v]
            lo, hi = ((-1, 1), (2, 0)) if v == 44 else ((1, 0), (1, 1))
            if omit is not None:
                lo, hi = (1, 0), (2, 0)
            edges[p].append((key, *lo))
            edges[key].append((p, -hi[0], -hi[1]))
            gaps.append((v, p, key))
        last[v] = key
    assert len(last) == (3 if omit is None else 2)
    dates = dict.fromkeys(pred, (0, 0))
    queue = deque(pred)
    pending = set(pred)
    steps = 0
    while queue:
        k = queue.popleft()
        pending.remove(k)
        x, y = dates[k]
        steps += 1
        assert steps < 1000000
        for j, a, b in edges[k]:
            u, v = dates[j]
            if positive(x + a - u, y + b - v):
                dates[j] = (x + a, y + b)
                if j not in pending:
                    pending.add(j)
                    queue.append(j)
    # Verify every bound without using the search decisions.
    for k, parents in pred.items():
        x, y = dates[k]
        for parent in parents:
            u, v = dates[parent]
            assert not positive(u - x, v - y)
    for v, i, j in gaps:
        x, y = (q - p for p, q in zip(dates[i], dates[j], strict=True))
        if omit is not None:
            assert y == 0 and 1 <= x <= 2
        elif v == 44:
            assert not positive(-1 - x, 1 - y) and not positive(x - 2, y)
        else:
            assert not positive(1 - x, -y) and not positive(x - 1, y - 1)
    # Existence of a strict topological order for the perturbation.
    assert H["extend"](pred, {next(iter(pred)): 0}, False) == len(pred)
    return len(gaps) + len(last)


def three_clocks(b, a):
    left = ((44, 150), (5, 254), (5, 255), (46, 188), (46, 189), (44, 151))
    right = (
        (46, 187),
        (5, 256),
        (5, 257),
        (5, 258),
        (44, 151),
        (44, 152),
        (46, 188),
        (46, 189),
        (46, 190),
        (5, 259),
    )
    for data, keys in ((b, left), (a, right)):
        assert induced(data, keys) == set(combinations(keys, 2))


def main():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((LOOPS / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    cases = list(H["panels"]())
    panels = list(map(read, cases))
    assert sum(len(data[1]) for data in panels) == 78080
    counts = [threshold(data) for data in panels]
    assert counts == [291, 291, 295, 292] * 2
    assert sum(counts) - 3 * len(counts) == 2314
    for omitted in (5, 44, 46):
        for data in panels:
            threshold(data, omitted)
    print("78080 events | 2314 gaps | checked threshold and all three pair controls")
    b, a = panels[1:3]
    assert len(b[1]) == 9639 and len(a[1]) == 9893
    bi, bo = ranges(b, B)
    ai, ao = ranges(a, A)
    assert {v: bi[v] + ao[v] for v in bi.keys() & ao.keys()} == LOW
    assert {v: bo[v] + ai[v] for v in bo.keys() & ai.keys()} == HIGH
    alt = (((46, 187), (46, 188)), ((46, 188), (46, 190)))
    rb, sa = ranges(b, alt[0]), ranges(a, alt[1])
    assert (rb[0][31], rb[1][31], sa[0][31], sa[1][31]) == (
        (202, 203),
        (201, 204),
        (203, 204),
        (202, 205),
    )
    assert rb[0].keys() & rb[1].keys() & sa[0].keys() & sa[1].keys() == {31}
    for data, end, payer in ((b, 254, 31), (a, 256, 29)):
        i = data[3][14, end][1]
        assert data[0][14][i - 2 : i + 1] == ((1, payer), (0, 5), (1, 5))
    earlier_payer(b, B, [230, 233], [(838, 850), (839, 849)])
    earlier_payer(a, A, [253, 256], [(850, 862)])
    for chain in (
        ((5, 228), (14, 227), (14, 235), (5, 236)),
        ((14, 253), (5, 253), (5, 255), (14, 254)),
    ):
        assert induced(b, chain) == set(combinations(chain, 2))
    price_test(b, a)
    both_readers(b, 70, 208)
    both_readers(a, 68, 216)
    three_clocks(b, a)
    print("27 | lower", sorted(LOW), "upper", sorted(HIGH), "| 46 bracketed by 31")
    print("19532 entries | 14 permits 1 and 5/6 | sharp spread K > 1 + sqrt(3)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
