"""What the six returns determine when every observer contributes a book."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source.py"))
SPANS = ((226, 228), (244, 245), (247, 248), (250, 251), (253, 254), (256, 257))


def records():
    data = decompress((HERE / "source.json.gz").read_bytes())
    assert sha256(data).hexdigest() == "94771f254e68be2a7b9aab53bd2ebeee2f102cc73557afdb2c1bd34a26f0a463"
    return json.loads(data)


def network(row, kind):
    """Match by directed ordinal. Each local index counts *entries* from zero."""
    roster = {int(k): v for k, v in row["roster"].items()}
    paid, got = defaultdict(list), defaultdict(list)
    parent, receipts, books = {}, {}, {}
    for address, raw in row[kind]["words"].items():
        u = int(address)
        w = books[u] = S["answer"](u, bytes.fromhex(raw), roster)
        n = row["start"][address][0]
        last = None
        for i, (incoming, peer) in enumerate(w):
            event = u, i
            if incoming:
                n += 1
                last = receipts[u, n] = event
                got[peer, u].append(event)
            else:
                if last is None:
                    key = "start", u, i
                else:
                    key = "wait", u, w[last[1]][1], i - last[1]
                parent[event] = last, key
                if peer != row["sink"]:
                    paid[u, peer].append(event)
    assert got.keys() == paid.keys()
    for (u, v), sends in paid.items():
        for out, arrival in zip(sends, got[u, v], strict=True):
            parent[arrival] = out, ("leg", u, v)
    assert len(parent) == sum(map(len, books.values()))
    return books, receipts, parent


def assignment(row, parent):
    """One strict witness. These prices have no status as time measurements."""
    unit = 100000
    block = 4 * unit

    def leg(u, v):
        return unit * (1 + row["roster"][str(v)][1].index(u))

    def cost(key):
        kind, u, v, *slot = key
        if kind == "leg":
            return leg(u, v)
        if kind == "start":
            return block * (2 - u % 2 + 2 * (v // 3)) + v % 3
        (number,) = slot
        return block * (1 + 2 * ((number - 1) // 3)) - leg(v, u) + (number - 1) % 3

    return {key: 10 * cost(key) for _, key in parent.values()}


def evaluate(books, parent, prices):
    """Integrate chains of the proposed response times and test every local order."""
    dates = {None: 0}
    assert min(prices.values()) > 0
    for event in parent:
        current, stack = event, []
        while current not in dates:
            stack.append(current)
            current = parent[current][0]
            assert len(stack) <= len(parent)
        for e in reversed(stack):
            prior, key = parent[e]
            dates[e] = dates[prior] + prices[key]
    for u, w in books.items():
        assert all(dates[u, i] < dates[u, j] for i, j in pairwise(range(len(w))))
    return dates


def paths(parent, receipts):
    def bill(x):
        event = receipts[12, x]
        while event is not None:
            event, key = parent[event]
            yield key

    rows = []
    for x, y in SPANS:
        form = Counter(bill(y))
        form.subtract(bill(x))
        rows.append(form)
    assert rows[-1] == rows[-2] == Counter({
        ("leg", 12, 25): 1, ("leg", 25, 42): 1,
        ("leg", 42, 25): 1, ("leg", 25, 12): 1,
        ("wait", 12, 27, 1): 1, ("wait", 25, 12, 1): 1,
        ("wait", 42, 25, 1): 1, ("wait", 25, 42, 1): 1,
    })
    contrast = rows[0].copy()
    contrast.subtract(rows[2])
    assert contrast == Counter({("wait", 12, 27, 2): 1, ("wait", 12, 27, 1): -1})
    keys = [(12, 27, 2), (25, 10, 1), (25, 12, 2), (44, 27, 1), (25, 12, 1)]
    minor = [[r[("wait", *k)] for k in keys] for r in rows[:5]]
    assert minor == [[1, 0, 1, 0, 0], [1, 1, 0, 0, 1], [0, 0, 1, 0, 0],
                     [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]]
    return keys


def transfer(row, books, receipts, parent):
    """Align the two payments by their actual peers. No prices enter the match."""
    pairs = ((27, 203, 206), (12, 253, 256), (25, 182, 185), (42, 136, 139),
             (25, 183, 186), (12, 254, 257), (27, 204, 207), (44, 149, 151))
    for (u, a, b), (v, c, d) in pairwise(pairs):
        senders, history = [], []
        for src, dst in ((a, c), (b, d)):
            issue, leg = parent[receipts[v, dst]]
            earlier, wait = parent[issue]
            assert leg == ("leg", u, v)
            assert earlier == receipts[u, src]
            assert issue == (u, earlier[1] + 1)
            assert wait[0] == "wait" and wait[-1] == 1
            assert row["start"][str(u)][2] == 1
            grant = row["collar"]["grants"].get(str(u), 0)
            assert grant + sum(2 * k - 1 for k, _ in books[u][:earlier[1]]) == 0
            senders.append(wait[2])
            history.append(books[u][:issue[1]])
        assert senders[0] == senders[1]
        if u == 27 and a == 203:
            assert senders == [46, 46]
        if (u, v) == (25, 42):
            assert history[0][-2:] == history[1][-2:]
            assert history[0][-3] == (0, 12) and history[1][-3] == (1, 10)
    # The outgoing word of 25 can remember one more entry than the model permits.
    # Trace the induced shift through all books. A single time assignment suffices.
    key = "memory", 25, 42
    changed = dict(parent)
    for i, item in enumerate(books[25]):
        if item == (0, 42) and i >= 3 and books[25][i-3:i] == ((1, 10), (0, 10), (1, 12)):
            prev, label = parent[25, i]
            assert label == ("wait", 25, 12, 1)
            changed[25, i] = prev, key
    return changed, key


def six(row):
    books, receipts, parent = network(row, "collar")
    assert len(books) == 241 and len(parent) == 9639
    prices = assignment(row, parent)
    base = evaluate(books, parent, prices)

    def six_times(d):
        return [d[receipts[12, y]] - d[receipts[12, x]] for x, y in SPANS]

    initial = six_times(base)
    changed, key = transfer(row, books, receipts, parent)
    more = dict(prices)
    more[key] = prices["wait", 25, 12, 1] + 1
    control = six_times(evaluate(books, changed, more))
    assert control[-1] == control[-2] + 1
    assert initial[-1] == initial[-2] and initial[0] > initial[2]
    for key in paths(parent, receipts):
        # The strict witness has slack in each of the five independent directions.
        for change in (-1, 1):
            other = prices.copy()
            other["wait", *key] += change
            evaluate(books, parent, other)

    shifted = {}
    for key, price in prices.items():
        kind, u, v = key[:3]
        offset = 0 if kind == "leg" else int(u == 25)
        if kind == "wait":
            offset -= int(v == 25)
        shifted[key] = price + offset
    moved = evaluate(books, parent, shifted)
    for (u, i), (prior, key) in parent.items():
        source = prior[0] if key[0] == "leg" else u
        assert moved[u, i] - base[u, i] == int(source == 25)
        if u == 27:
            assert moved[u, i] == base[u, i]
    assert six_times(moved) == [t + 1 for t in initial]
    # A shift of just one flight preserves every exterior receipt interval.
    alternative = dict(prices)
    alternative["leg", 25, 12] += 1
    for k in prices:
        if k[:3] == ("wait", 12, 25):
            alternative[k] -= 1
    dates = evaluate(books, parent, alternative)
    for event, (_, k) in parent.items():
        assert dates[event] - base[event] == int(k == ("leg", 25, 12))
    assert six_times(dates) == six_times(moved)
    print("All 241 books ordered. The six intervals can move together.")


def four(row):
    """Two competing round trips in B/inside. Entries are zero-based."""
    books, _, parent = network(row, "inside")
    intervals = [(31, 28), (31, 33), (31, 62), (46, 33), (71, 30), (71, 32)]
    assert [books[u][i][0] for u, i in intervals] == [0, 0, 1, 1, 1, 0]
    assert all(books[u][i][0] == books[u][i + 1][0] for u, i in intervals)

    # Move each dated event back to its predecessor once per link or wait.
    # This proves the identity without choosing any numerical clock prices.
    totals = Counter()
    gaps = Counter()
    for u, i in intervals:
        gaps[u, i + 1] += 1
        gaps[u, i] -= 1
    # Each signed index selects the event at its absolute value.
    for u, terms in (
        (31, (63, -62, 59, 58, -33, -32)),
        (46, (-61, -60, -58, 56, 34, -33, 31, 28)),
        (50, (33, 32, -15, -14)),
        (71, (-32, -30, 15, 14)),
    ):
        for index in terms:
            e = u, abs(index)
            pred, label = parent[e]
            sign = 1 if index > 0 else -1
            gaps[e] -= sign
            gaps[pred] += sign
            totals[label] += sign
    assert not any(gaps.values()), +gaps
    assert totals == Counter({
        ("wait", 31, 46, 1): 1, ("wait", 31, 50, 1): -1,
        ("wait", 46, 31, 3): 1, ("wait", 46, 71, 3): -1,
        ("wait", 71, 46, 1): 1, ("wait", 71, 96, 1): -1,
    })
    print("Three receipt gaps and three issue gaps require a response contrast.")


def check():
    panels = records()
    for row in panels.values():
        for kind in ("two", "inside", "collar"):
            books, _, parent = network(row, kind)
            evaluate(books, parent, assignment(row, parent))
    six(panels[S["B"]])
    four(panels[S["B"]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
