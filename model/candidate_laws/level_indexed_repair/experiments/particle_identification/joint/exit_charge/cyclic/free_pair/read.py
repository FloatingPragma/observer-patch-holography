"""Audit ordinary releases independently of the native service and its queue."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
layout = run_path(str(HERE / "layout.py"))
panel = run_path(str(HERE / "panel.py"))


def coincidence(prefix):
    """The detector sees just the receipt/issue bits of two successive entries."""
    first, second = prefix
    assert first
    return second


def replay(roster, hands, src, present, ends, reverse, *, filled=None, first_lane=0):
    """Scalar service by pushing the funded frontier, with no supplied timings."""
    balance = Counter({u: 1 for u in hands})
    for u, extra in zip(src, present):
        balance[u] += extra
    door = {u: roster[u].index(v) for u, v in hands.items()}
    books = defaultdict(bytearray)
    lane = first_lane
    funded = {u for u in src if balance[u] > 1}
    work = 0
    while funded:
        inbox = defaultdict(list)
        for u in sorted(funded):
            if u % 2 != lane:
                continue
            assert u in hands
            for _ in range(min(3, balance[u] - 1)):
                k = door[u]
                v = roster[u][k]
                assert v in door or v in ends
                books[u].append(k)
                inbox[v].append(u)
                balance[u] -= 1
                door[u] = (k + 1) % 3
                work += 1
                assert work <= 4 * len(roster)
        funded = {u for u in funded if balance[u] > 1}
        for v, senders in inbox.items():
            priority = sorted((i for i in roster[v] if i is not None), reverse=reverse)
            for u in sorted(senders, reverse=reverse):
                books[v].append(3 + priority.index(u))
                balance[v] += 1
            if balance[v] > 1:
                funded.add(v)
        lane ^= 1
    assert all(balance[u] == 1 for u in hands)
    if filled is None:
        filled = ends[:sum(present)]
    assert all(balance[u] == int(u in filled) for u in ends)
    return {u: bytes(b) for u, b in books.items()}


def forecast(word, delay):
    # Signed difference for the first two arrivals, in service halves.
    delta = 2 + 2 * (delay[1] - delay[0])
    out = [delta == 0]
    for c in word:
        delta = abs(delta) + {"I": 0, "X": -4, "T": -2}[c]
        out.append(delta == 0)
    return out


def audit(level, data):
    anchor, turn, n = panel["ANCHORS"][level]
    cases = data["cases"]
    r = {int(k): row for k, row in data["roster"].items()}
    assert len(r) == len(data["roster"])
    labels = layout["mount"](n, r.__getitem__, anchor, turn)
    assert set(r) == set(labels.values())
    for u, row in r.items():
        assert len(row) == 3
        for v in row:
            if v is not None:
                assert v % 2 != u % 2
                if v in r:
                    assert u in r[v]
    _, source, rings, ends = layout["pattern"](n)
    downstream = set(r) - {labels[p] for p in source}
    observers = [labels[row[3]] for row in rings]
    releases = list(panel["releases"](level))
    assert set(cases) == {key for key, *_ in releases}
    total = Counter()
    paired = {}
    for key, word, delay, present in releases:
        hands, src, obs, stops = layout["wire"](labels, word, delay)
        assert obs == observers and stops == [labels[p] for p in ends]
        assert len(cases[key]) == 2
        for reverse, run in enumerate(cases[key]):
            books = {int(u): bytes.fromhex(b) for u, b in run.items()}
            assert len(books) == len(run)
            assert books == replay(r, hands, src, present, stops, bool(reverse))
            reports = [coincidence([i >= 3 for i in books[u][:2]]) for u in obs]
            total["runs"] += 1
            if sum(present) == 1:
                assert not any(reports)
                assert all(len(books[u]) == 2 for u in obs)
                total["singles"] += 1
                continue
            assert reports == forecast(word, delay)
            assert all(len(books[u]) == 4 for u in obs)
            work = sum(len(b) for b in books.values()) // 2
            assert work == 32*n - 6 + 2*sum(delay) - 2*word.count("T")
            paired[word, reverse, delay] = {u: books.get(u, b"") for u in downstream}

    for word in sorted({w for _, w, *_ in releases}):
        for rev in (0, 1):
            a, b, low, high = (paired[word, rev, d] for d in
                               ((1, 0), (0, 1), (0, 0), (1, 1)))
            assert low == high
            assert all(sorted(a[u]) == sorted(b[u]) == sorted(low[u]) for u in a)
            differing = {u for u in a if a[u] != b[u]}
            if "T" in word:
                cut = word.index("T") + 1
                u = observers[cut]
                assert differing == set(observers[:cut + 1])
                assert a[u][0] != b[u][0] and a[u][1] < 3 and b[u][1] < 3
                total["trims"] += 1
            else:
                assert differing == set(observers)
                assert all((a[u][1] >= 3) != (b[u][1] >= 3) for u in observers)
                assert all(low[u][1] < 3 for u in observers)
                total["routes"] += 1
                total["comparisons"] += n
    return total, observers


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == set(map(str, panel["ANCHORS"]))
    totals = Counter()
    for level in panel["ANCHORS"]:
        result, observers = audit(level, data[str(level)])
        totals.update(result)
        print(level, observers, result)
    print(totals)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
