"""Matched cuts, blind recognition and exact mixture tests for the two drives."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "moved.py"))
ORBITS = run_path(str(HERE / "orbits.py"))
ID = run_path(str(HERE / "identify.py"))
R = M["READ"]
SKIP = R["SKIP"]
CENTRES = M["CENTRES"]


def table(states, c):
    return Counter(tuple(s[i] for i in (c, *CENTRES[c])) for s in states)


def features(d, report, c):
    peers = CENTRES[c]
    menus = defaultdict(Counter)
    marks = Counter()
    for (issue, *arms), count in report.items():
        payee = d[c][issue]
        menus[tuple(arms)][payee] += count
        marks[
            tuple(payee == i or d[i][k] == c for i, k in zip(peers, arms, strict=True))
        ] += count
    contrasts = []
    biased = absent = 0
    for arms in product(range(3), repeat=3):
        options = [i for i, k in zip(peers, arms, strict=True) if d[i][k] != c]
        counts = menus.get(arms, Counter())
        assert set(counts) <= set(options)
        absent += len(options) - len(counts)
        biased += len({counts[i] for i in options}) > 1
        contrasts.extend(counts[i] - counts[options[0]] for i in options[1:])
    assert len(menus) <= 26
    entropy = (
        sum(n * log(t.total() / n) for t in menus.values() for n in t.values())
        / marks.total()
    )
    return (
        tuple(marks[k] for k in product((False, True), repeat=3)),
        tuple(contrasts),
        entropy,
        biased,
        absent,
    )


def entropy_product(report):
    """Exponential of sample count times conditional entropy, with no rounding."""
    totals = Counter()
    for (_, *triple), count in report.items():
        totals[tuple(triple)] += count
    return F(prod(n**n for n in totals.values()), prod(n**n for n in report.values()))


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for i in range(len(v)):
            x = v[i]
            if not x:
                continue
            if i not in basis:
                basis[i] = [y / x for y in v]
                break
            v = [a - x * b for a, b in zip(v, basis[i], strict=True)]
    return len(basis)


def mixtures(d, samples):
    counts, contrasts = [], []
    missing = []
    for t in samples:
        x, y = (features(d, table(t, c), c) for c in CENTRES)
        missing.append((x[-1], y[-1]))
        counts.append(x[0] + y[0])
        contrasts.append(x[1] + y[1])
    assert all(sum(col) == 0 for col in zip(*contrasts, strict=True))
    target = tuple(map(sum, zip(*counts, strict=True)))
    # Equal seven-class subsets. All seven nonempty patterns are included.
    hits = sum(
        all(
            2 * sum(counts[j][i] for j in subset) == total
            for i, total in enumerate(target)
        )
        for subset in combinations(range(14), 7)
    )
    print("Missing choices", missing)
    ranks = tuple(rank(r) for r in (counts, contrasts))
    print("Ranks and seven-class matches", ranks, hits, flush=True)
    assert ranks == (8, 13) and hits == 0


def verify_step(doors, n, k, stride):
    d = [[i if i < 12 else -1 for i in a] for a in doors[:12]]
    left = ORBITS["openings"](d)
    assert len(left) == 9 * n
    for _ in range(9):
        start = state = next(iter(left))
        seq = []
        for _ in range(n):
            left.remove(state)
            seq.append(state)
            state = ORBITS["advance"](d, state, 7)
        assert start == state
        assert all(
            ORBITS["advance"](d, s, 1) == seq[(i + stride) % n]
            for i, s in enumerate(seq)
        )
    assert not left and n == 14 * k


def forecast(long, j, k, stride):
    return [long[(stride * (SKIP + i) + j - SKIP) % len(long)] for i in range(k)]


def cyclic(w):
    return min(w[i:] + w[:i] for i in range(0, len(w), 2))


def words(states, d, slots):
    # Generate the paired local words from the original drive's reports
    # under the alternative entrance, before reading any control books.
    result = {c: bytearray() for c in CENTRES}
    for state in states:
        s = list(state)
        parent, i = 12, 1
        while i < 12:
            s[i] = (s[i] + 1) % 3
            if i in result:
                result[i].extend((slots[i][parent], s[i]))
            parent, i = i, d[i][s[i]]
    return {c: bytes(w) for c, w in result.items()}


def windows(words_x, n):
    index = {}
    for j, w in enumerate(words_x):
        doubled = w + w
        for i in range(0, len(w), 2):
            if index.setdefault(doubled[i : i + 2 * n], j) != j:
                return None
    return index


def inspect_fresh(fresh, long, n, k, stride, base, data):
    d, slots = R["contacts"](base, 1)
    panels = [forecast(long, j, k, stride) for j in range(14)]
    assert set().union(*map(set, panels)) == set(long) and len(set(long)) == n
    predicted = [words(t, d, slots) for t in panels]
    bank = [w[0] for w in predicted]
    assert all((len(w[0]), len(w[3])) == (966, 432) for w in predicted)
    assert windows(bank, 143) is None
    index = windows(bank, 144)
    assert index is not None
    assert sorted(Counter(cyclic(w[3]) for w in predicted).values()) == [7, 7]
    for c in CENTRES:
        assert len({frozenset(table(t, c).items()) for t in panels}) == 14
    mixtures(d, panels)
    assert sorted(r["phase"] for r in fresh) == list(range(14))
    for row in fresh:
        for field in ("sites", "first", "incoming", "doors"):
            assert row[field] == base[field]
        # Use X alone, with no label. Check both books over their final
        # two cycles, and the registered reports against the forecast.
        x = bytes.fromhex(row["words"][0])
        label = index[x[-288:]]
        for c in CENTRES:
            tape = bytes.fromhex(row["words"][c])
            w = predicted[label][c]
            assert tape[-2 * len(w) : -len(w)] == tape[-len(w) :]
            assert cyclic(tape[-len(w) :]) == cyclic(w)
        entries, bad, _, t, _ = R["paths"](row, 1, k)
        assert entries == 2142
        assert bad == int(row["level"] == 202 and row["phase"] >= 7)
        assert label == row["phase"]
        assert t == panels[label]
        ID["test_registered"](data, t, d, row["words"], table)
    return len(fresh) * k


def check():
    fresh = M["rows"]("phase.json.gz")
    assert len(fresh) == 56
    predictions = 0
    for w, a, b in M["settings"]():
        level = b["level"]
        n, k, stride = M["compare"](w, a, b)
        entries, bad, _, t, _ = R["paths"](a, 7, n)
        assert entries == (19173 if level == 2 else 19172) and not bad
        entries, bad, d, u, _ = R["paths"](b, 1, k)
        assert entries == 19273 and not bad and u == forecast(t, 0, k, stride)
        if not b["priority"]:
            verify_step(d, n, k, stride)
        r = M["passive"](M["books"](a), M["books"](b))
        for c, peers in CENTRES.items():
            g = R["gram"]([r[i] for i in peers])
            assert R["measure"](t, R["contacts"](a)[0], c)[0] == R["features"](g)
        x, y = (features(d, table(u, c), c) for c in CENTRES)
        print("Second drive", level, x[2:], y[2:], flush=True)
        assert x[2] > y[2] and x[3] and y[3]
        assert entropy_product(table(u, 0)) > entropy_product(table(u, 3))
        assert entropy_product(table(t, 0)) < entropy_product(table(t, 3))
        data = ID["build"](d, R["contacts"](b, 1)[1], ORBITS, table, words, cyclic)
        ID["test_registered"](data, u, d, b["words"], table)
        cases = [
            r for r in fresh if r["level"] == level and r["priority"] == b["priority"]
        ]
        predictions += inspect_fresh(cases, t, n, k, stride, b, data)
    print(predictions, "matched twelve-reader cuts")
    assert predictions == 48440


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
