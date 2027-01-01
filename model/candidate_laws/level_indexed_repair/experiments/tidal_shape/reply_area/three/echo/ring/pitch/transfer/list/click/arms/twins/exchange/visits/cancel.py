"""Compare opposite orders in each worker's own book and cancel four unknown prices."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
V = HERE
A = run_path(str(V / "alternating.py"))
G = run_path(
    str(
        A["E"]["LAW"]
        / "openRSI/switch/transit/intake/dial/radar/inquiry/gateway/groups.py"
    )
)
S = G["S"]
IDS = A["IDS"]
SHA = "f1748e20d7130d9d18f92edf5f77b88eab00d901849aaa35cf023cf9824c0e9e"
TRIALS = ((25, 5), (37, 5), (55, 5), (73, 5), (25, 0))


def local_positions(b):
    # Consecutive issues in one group. No further deposit during a group.
    positions = []
    for book in b:
        step = -1
        row = []
        for op in book:
            step = -1 if op >= 3 else (step + 1) % 3
            row.append(step)
        positions.append(row)
    return positions


def groups(paid, positions, path, occurrence):
    """For each emitter, use its specified adjacent pair and its reversed pair."""
    target = {(w, s): (v, r) for v, items in enumerate(paid) for r, w, s in items}
    a, b1, p, q, e, f = path
    allpairs = []
    # The order here is the order of the chain. A negative spacing runs backwards in that book.
    for u, x, y in ((p, b1, q), (e, q, f), (q, e, p), (b1, p, a)):
        choices = defaultdict(list)
        for j, pos in enumerate(positions[u]):
            for i in range(j - pos, j):
                if (u, i) not in target or (u, j) not in target:
                    continue
                v, r = target[u, i]
                w, s = target[u, j]
                if (v, w) == (x, y):
                    choices[j - i].append((i, j, r, s))
                elif (v, w) == (y, x):
                    choices[i - j].append((j, i, s, r))
        bywidth = {
            abs(d): marks[occurrence]
            for d, marks in choices.items()
            if len(marks) > occurrence
        }
        if set(bywidth) != {1, 2}:
            return None
        assert len(choices) == 2
        small, wide = bywidth[1], bywidth[2]
        assert 2 * (small[1] - small[0]) + wide[1] - wide[0] == 0
        allpairs.append((u, small, wide))
    return allpairs


def local_terms(dates, paid, path, pairs, width, occurrence=0):
    """Return S and I, plus the hidden issue intervals solely for the control."""
    a, b, p, q, e, f = path
    ra, sa = [(r, s) for r, u, s in paid[b] if u == a][occurrence]
    rf, sf = [(r, s) for r, u, s in paid[e] if u == f][occurrence]
    (_, _, bp, qp), (_, _, qe, fe), (_, _, eq, pq), (_, _, pb, ab) = [
        pair[width] for pair in pairs
    ]
    sponsor = (dates[a][ab] - dates[a][sa]) + (dates[f][fe] - dates[f][sf])
    arrival = (
        (dates[b][bp] - dates[b][ra]),
        (dates[q][qe] - dates[q][qp]),
        (dates[e][eq] - dates[e][rf]),
        (dates[p][pb] - dates[p][pq]),
    )
    issues = tuple(
        dates[u][pair[width][1]] - dates[u][pair[width][0]]
        for pair in pairs
        for u in [pair[0]]
    )
    return sponsor, arrival, issues


def unequal(t, paid, positions, d):
    # Stretch each issue group differently by station. Carry every change to the matched receipt.
    z = [
        [32 * x + u * max(0, j) for x, j in zip(row, positions[u], strict=True)]
        for u, row in enumerate(t)
    ]
    for v, items in enumerate(paid):
        for r, u, s in items:
            z[v][r] = z[u][s] + 32 * d
    for u, row in enumerate(z):
        assert all(x < y for x, y in zip(row, row[1:]))
        assert all(
            row[i] - row[i - 1] == 8000 + u
            for i, pos in enumerate(positions[u])
            if pos > 0
        )
    return [[x - 71137 * u for x in row] for u, row in enumerate(z)]


def check():
    raw = decompress((HERE / "spacings.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    observed = Counter()
    probes = Counter()
    withheld = Counter()
    recipes = set()
    for pr, pair, h, first, src, m, dose, logs, words, marks in json.loads(raw):
        b = tuple(map(bytes.fromhex, words))
        assert src in pair and (m, dose) in TRIALS
        recipes.add((pr, tuple(pair), tuple(h), first, src, m, dose))
        assert sorted((i, k, n) for i, k, n, _ in logs) == sorted(
            (i, k, n) for i in pair for k, n in ((m, 3), (m + 24, dose))
        )
        for i, k, n, cut in logs:
            w = b[IDS.index(i)][:cut]
            assert w[-1] >= 3 and sum(c >= 3 for c in w) >= k
            assert (
                sum(
                    c >= 3
                    for c in w[
                        : max([j + 1 for j, t in enumerate(w) if t < 3], default=0)
                    ]
                )
                < k
            )
        paid = S["D"]["routes"](pr, b)
        path = tuple(IDS.index(i) for i in A["PATHS"][int(pair[0] == 10)])
        positions = local_positions(b)
        pairs = groups(paid, positions, path, 0)
        assert bool(pairs) == bool(dose)
        observed[m, dose] += 1
        if not pairs:
            continue
        repeat = groups(paid, positions, path, 1)
        if repeat:
            assert all(
                len({j for group in (p, q) for branch in group[1:] for j in branch[:2]})
                == 8
                for p, q in zip(pairs, repeat, strict=True)
            )
        fixed = S["appointments"](b, paid, pr, first)
        off, group = G["groups"](b)
        for d in (100, 200):
            t = G["fit"](b, paid, fixed, off, group, d)
            for scale, dates in ((1, t), (32, unequal(t, paid, positions, d))):
                terms = []
                for width in (1, 2):
                    s, r, i = local_terms(dates, paid, path, pairs, width)
                    r = sum(r)
                    assert s - r == 2 * scale * d + sum(i)
                    terms.append((s - r, i))
                (x, j), (y, k) = terms
                assert all(2 * a + b == 0 for a, b in zip(j, k, strict=True))
                assert 2 * x + y == 6 * scale * d
                assert (x + y == 4 * scale * d) == (scale == 1)
                if repeat:
                    s1, r1, _ = local_terms(dates, paid, path, repeat, 1, 1)
                    s2, r2, _ = local_terms(dates, paid, path, repeat, 2, 1)
                    # Hold out the 8 interval of the second, reversed comparison.
                    predicted = 2 * (s1 - sum(r1)) + s2 - sum(r2[1:]) - (2 * x + y)
                    assert predicted == r2[0]
                    withheld[d, scale] += 1
                probes[d, scale] += 1
                if len(recipes) == 1:
                    print(d, scale, terms)
    assert len(recipes) == 200 and observed == {trial: 40 for trial in TRIALS}
    assert probes == {(d, scale): 160 for d in (100, 200) for scale in (1, 32)}
    print(observed, probes, withheld)
    assert withheld == {(d, scale): 80 for d in (100, 200) for scale in (1, 32)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
