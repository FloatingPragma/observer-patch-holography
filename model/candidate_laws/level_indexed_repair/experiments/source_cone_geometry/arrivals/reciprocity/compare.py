"""Verify the travel table and compare local clock rates. Standard library only."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, groupby
import json
import lzma
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "check.py"))


def read(words):
    """Credit-to-intake map and the first receipts of marked signals."""
    index, first = [0], {}
    for send, block in groupby(words, lambda w: w % 8 < 3):
        if send:
            continue
        k = index[-1] + 1
        for word in block:
            assert word % 8 <= 5
            index.append(k)
            for bit in range(5):
                if word >> (bit + 3) & 1:
                    first.setdefault(bit, len(index) - 1)
    return bytes(index), first


def matrix(words):
    raw, intake = [], []
    for i, book in enumerate(words):
        dates, first = read(book)
        row = tuple(first[j] if j != i else 0 for j in range(len(words)))
        raw.append(row)
        intake.append(tuple(dates[c] for c in row))
    return raw, intake


def rank(rows):
    basis = {}
    for row in rows:
        row = list(map(Fraction, row))
        for j in range(len(row)):
            a = row[j]
            if not a:
                continue
            if j not in basis:
                basis[j] = [x / a for x in row]
                break
            row = [x - a * y for x, y in zip(row, basis[j])]
    return len(basis)


def conditions(t):
    for i, j, k in combinations(range(len(t)), 3):
        row = [0] * len(t)
        row[i] = t[i][j] - t[i][k]
        row[j] = t[j][k] - t[j][i]
        row[k] = t[k][i] - t[k][j]
        yield row


def verify_routes(books, sites, rows):
    """Discard payloads. Queue each issue until its directed ordinal is received."""
    pending = defaultdict(deque)
    signals = [1 << i for i in range(len(sites))]
    all_bits = (1 << len(sites)) - 1
    found = signals.copy()
    offsets = [0] * len(sites)
    credits = [0] * len(sites)
    events, targets = [], []
    for i, h in enumerate(sites):
        near, priority, text = books[h]
        events.append(bytes(w & 7 for w in bytes.fromhex(text)))
        row = rows[i]
        assert row.count(0) == 1 and not row[i]
        expected = [0] * (1 + max(row))
        for j, c in enumerate(row):
            expected[c] |= signals[j]
        targets.append(expected)

    while not all(mask == all_bits for mask in found):
        before = sum(offsets)
        for i, h in enumerate(sites):
            near, priority, _ = books[h]
            for w in events[i][offsets[i]:]:
                if w < 3:
                    if near[w] in books:
                        pending[h, near[w]].append(found[i])
                else:
                    q = pending[priority[w - 3], h]
                    if not q:
                        break
                    credits[i] += 1
                    incoming = q.popleft()
                    if found[i] != all_bits:
                        assert (incoming & ~found[i]) == targets[i][credits[i]]
                        found[i] |= incoming
                offsets[i] += 1
        assert sum(offsets) > before


def table(books, sources, fingerprint):
    data = lzma.decompress((HERE / "credits.xz").read_bytes())
    proof = json.loads((HERE / "manifest.json").read_bytes())
    sites = sorted(books)
    n = len(sites)
    assert proof["control"] == fingerprint
    assert len(set(proof["runs"])) == len(proof["runs"]) == n // 5 == 510
    assert len(data) == n * n and n == 2550
    assert sha256(data).hexdigest() == proof["sha256"]
    assert proof["sha256"] == "09f3ebeadc653c68411d694bd69b7e390f0e03a1d9a298962c28798d4f86a20e"
    rows = [data[i::n] for i in range(n)]
    verify_routes(books, sites, rows)
    refs = [sites.index(s) for s in sources]
    times = []
    original = {}
    for i, h in enumerate(sites):
        words = bytes.fromhex(books[h][2])
        dates, first = read(words)
        # All first readings have a following issue closing the intake.
        last_issue = max(j for j, w in enumerate(words) if (w & 7) < 3)
        assert sum((w & 7) >= 3 for w in words[:last_issue]) >= max(rows[i])
        if i not in refs:
            assert all(first[j] == rows[i][s] for j, s in enumerate(refs))
            original[h] = tuple(dates[first[j]] for j in range(5))
        times.append(rows[i].translate(dates.ljust(256, b"\x00")))
    return sites, refs, original, rows, times


def fit(x, y):
    """Use only the first four directions. y = a*x + b."""
    assert len(x) == len(y) == 4
    j = next((j for j in range(1, 4) if x[j] != x[0]), None)
    if j is None:
        return "undetermined" if len(set(y)) == 1 else "incompatible"
    a = Fraction(y[j] - y[0], x[j] - x[0])
    b = y[0] - a * x[0]
    if a <= 0 or any(a * u + b != v for u, v in zip(x, y)):
        return "incompatible"
    return a, b


def transfer(sites, refs, original, times):
    counts, confirmed = Counter(), {}
    for i, h in enumerate(sites):
        if i in refs:
            continue
        x = original[h]
        y = tuple(times[s][i] for s in refs)
        model = fit(x[:4], y[:4])
        if isinstance(model, str):
            counts[model] += 1
            continue
        a, b = model
        prediction = (y[4] - b) / a
        counts[a, b, prediction == x[4]] += 1
        if a == 1 and b == 0 and prediction == x[4]:
            confirmed[i] = x
    pairs = Counter(abs(times[i][j] - times[j][i]) for i, j in combinations(confirmed, 2))
    panel = {sites[i]: x for i, x in confirmed.items()}
    return counts, pairs, parent["summary"](panel)


def triangle(books, sites, rows, times):
    """Compare simultaneous arrivals with a forecast using no source bits."""
    data = json.loads((HERE / "triangle.json").read_bytes())
    assert data["sources"] == [492, 1838, 1026, 2374, 898]
    stations = data["sources"][:3]
    ix = [sites.index(h) for h in stations]
    silent = {h: (a, b, bytes(w & 7 for w in bytes.fromhex(words)).hex())
              for h, (a, b, words) in books.items()}
    for j in stations:
        distance, arrival = parent["forecast"](silent, j)
        for i in stations:
            if i != j:
                assert distance[i] == 28 and arrival[i] == rows[sites.index(i)][sites.index(j)]
    runs = {}
    for mode, fingerprint, records in data["runs"]:
        assert len(fingerprint) == 64 and mode not in runs
        assert [r[0] for r in records] == stations
        words = [bytes.fromhex(r[2]) for r in records]
        for h, book in zip(stations, words):
            assert len(book) == 93
            assert all((w % 8 < 3) == (k % 6 < 3) for k, w in enumerate(book))
            if mode == "ordinary":
                assert bytes(w % 8 for w in book) == bytes.fromhex(silent[h][2])[:93]
        runs[mode] = matrix(words)
    for result, table in zip(runs["ordinary"], (rows, times)):
        assert result == [tuple(table[i][j] for j in ix) for i in ix]
    return runs


def audit():
    openings = list(parent["reader"]["archive"]())
    for _, sources, _, books in openings:
        raw, dates = matrix([bytes.fromhex(books[h][2]) for h in sources])
        assert rank(conditions(raw)) == 5
        eq = list(conditions(dates))
        assert rank(eq) == 4 and all(sum(row) == 0 for row in eq)
        assert dates == list(zip(*dates))
    _, sources, fingerprint, books = openings[0]
    sites, refs, original, raw, times = table(books, sources, fingerprint)
    return transfer(sites, refs, original, times), triangle(books, sites, raw, times)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
