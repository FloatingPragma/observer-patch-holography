"""Predict two marks from later signed payments across four ordinary links."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIM = range(32, 38)
PAIRS = tuple(combinations(RIM, 2))


def witness_row(near, priority, words, source, a, b):
    """One cleared purchase. words[w] is only the new signed byte span at witness w."""
    result = []
    for target in (a, b):
        total = int(source == target)
        for w in near[target]:
            w = int(w)
            if w == 40:
                continue
            assert w < 32
            issue = list(near[w]).index(target)
            arrival = 3 + list(priority[w]).index(target)
            for byte in words[w]:
                mark = int(byte) & 7
                total += (mark == issue) - (mark == arrival)
        result.append(total)
    assert tuple(result) in ((0, 0), (1, 0), (0, 1))
    return tuple(result)


def det(row_a, row_b):
    """Rows indexed by buyer, both reporting the columns in order a,b."""
    return row_a[0] * row_b[1] - row_a[1] * row_b[0]


def pulse(state, source, near, trace=True):
    # One extra unit moves until collection. Only non-rim marks enter the readout.
    last = list(state)
    u = source
    if not trace:
        while u != 40:
            d = last[u] = (last[u] + 1) % 3
            u = near[u][d]
        return last, None
    out = [0] * 6
    out[source - 32] = 1
    while u != 40:
        d = last[u] = (last[u] + 1) % 3
        v = near[u][d]
        if 32 <= v < 38:
            out[v - 32] += 1  # u writes an issue to v
        elif u >= 32 and v < 32:
            out[u - 32] -= 1  # v writes a receipt from u
        u = v
    assert sum(out) == 1 and 1 in out
    return last, out


def ordered(start, near, first, second):
    """Two purchases in chronological order after the four preparatory grants."""
    mid, x = pulse(start, first, near)
    end, y = pulse(mid, second, near)
    a, b = sorted((first - 32, second - 32))
    rows = ((x[a], x[b]), (y[a], y[b]))
    return end, (rows if first < second else rows[::-1])


def compare(state, near, audit, control, totals):
    cache = {(): state}

    def pre(sources):
        if sources not in cache:
            cache[sources] = pulse(pre(sources[:-1]), sources[-1], near, False)[0]
        return cache[sources]

    for u, v in PAIRS:
        other = tuple(i for i in RIM if i not in (u, v))
        scores = []
        for i, j in ((u, v), (v, u)):
            end, rows = ordered(pre(other), near, i, j)
            scores.append(det(*rows))
            assert end == state
            assert rows[int(j == v)][int(j == v)] == int(state[j] == 1)
            if (u, v) == (32, 33):
                totals.update({k: t for k, t in enumerate(rows[0] + rows[1])})
        joint = int(state[u] == state[v] == 1)
        assert sum(scores) == 2 * joint
        audit[u, v, scores[0], scores[1]] += 1
        if control:
            result = 0
            for i, j in ((u, v), (v, u)):
                _, rows = ordered(pre(other[:-1]), near, i, j)
                result += det(*rows)
            audit["missing"] += result != 2 * joint


def correction(raw, totals, p, n, joint):
    r = [F(t, 3 * n) for t in raw]
    h = [F(totals[k], 2 * n) for k in range(4)]
    diag = F(p[0] * p[1], n * n)
    dr = det(r[:2], r[2:])
    dh = det(h[:2], h[2:])
    terms = (-r[1] * r[2], r[0] * r[3] - diag, dh - dr, F(joint, n) - dh)
    assert sum(terms) == F(joint, n) - diag
    print("32,33 correction terms", *map(float, terms), "sum", float(sum(terms)))


def main():
    reader = run_path(str(HERE / "reports.py"))
    near, data = reader["load"]()
    assert all(v < 32 or v == 40 for i in RIM for v in near[i])
    expected = [
        (268945, 21190, 13117, 188268, 276),
        (145730, 19966, 15652, 310172, 291),
    ]
    for bank in (0, 1):
        audit = Counter()
        totals = Counter()
        raw = [0] * 4
        p = [0, 0]
        n = 0
        for idx, (_, cold, tree) in enumerate(reader["rows"](data)):
            state, reads = (cold, tree)[bank]
            compare(state, near, audit, idx % 256 == 0, totals)
            n += 1
            for k, x in enumerate((0, 1, 6, 7)):
                raw[k] += reads[x]
            for k in range(2):
                p[k] += state[k + 32] == 1
        signs = ((1, 1), (1, -1), (-1, 1), (0, 0))
        counts = tuple(sum(audit[u, v, s, t] for u, v in PAIRS) for s, t in signs)
        assert n == 32768 and sum(counts) == 15 * n
        assert counts + (audit["missing"],) == expected[bank]
        print(
            ("Cold", "Trees")[bank],
            "++, +-, -+, 00",
            counts,
            "omitted grant errors",
            audit["missing"],
        )
        if not bank:
            assert (audit[32, 35, 1, -1], audit[32, 35, -1, 1]) == (4275, 302)
            assert [totals[k] for k in range(4)] == [48541, 2135, 2077, 48729]
            assert raw == [77365, 9033, 9364, 77417] and p == [24256, 24276]
            assert audit[32, 33, 1, 1] == 18204
        correction(raw, totals, p, n, audit[32, 33, 1, 1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
